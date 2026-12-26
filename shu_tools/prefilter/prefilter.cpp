// prefilter.cpp - lightweight pre-filter of GRAW events: shuAnalysis denoising and the two most separated
// pixels of every projection. No vertex search, no line fit, no alpha/carbon assignment.
//
// Usage: prefilter OUTPUT.root <tpcReco options: --meta.configJson, --input.dataFile, ...>
//   environment: PREFILTER_TPCRECO_LINE=0  do not run the straight-line fit of TPCReco (faster)
//                PREFILTER_PART=K/N       only part K (0..N-1) of the events, for parallel jobs
//                PREFILTER_SHU_CONFIG=file shuAnalysis parameters (JSON), default: built-in values
//
// Trees: prefilterTree       one entry per event (skipped events included)
//        tpcrecoNoVertexTree TPCReco quantities that need no vertex, same entries (for the comparison only):
//                            raw / threshold-filtered charge map, RecHitBuilder clean cluster and the 3D line
//                            fit with the dE/dx (vertex) hypothesis switched off
//
// Compiled with -fno-access-control: TrackBuilder::minTkLenghtWithHypothesis has no setter, and it is the only
// switch of the dE/dx hypothesis fit. The TPCReco sources and libraries are not changed.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TStopwatch.h>
#include <TTree.h>
#include <TVector2.h>
#include <TVector3.h>

#include "TPCReco/ConfigManager.h"
#include "TPCReco/EventSourceFactory.h"
#include "TPCReco/EventTPC.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/ShuConfig.h"
#include "TPCReco/ShuDenoising.h"
#include "TPCReco/ShuTrack2D.h"
#include "TPCReco/TrackBuilder.h"

namespace {
constexpr double kMissing = -999.;                                     // value of quantities that do not exist
const char *kPlane[3] = {"U", "V", "W"};
const char *kPairName[3] = {"UV", "UW", "VW"};
constexpr int kPairPlanes[3][2] = {{0, 1}, {0, 2}, {1, 2}};
constexpr double kInsideMargin = 5.;                                // [mm]

struct Ends { TVector2 p[2]; };                                     // X = time [mm], Y = strip [mm]

// distance of the endpoint times of two planes; swapped: endpoint 1 of A belongs to endpoint 2 of B
double timeDistance(const Ends &a, const Ends &b, bool swapped) {
  return std::hypot(a.p[0].X() - b.p[swapped].X(), a.p[1].X() - b.p[!swapped].X());
}
} // namespace

int main(int argc, char **argv) {
  if (argc > 4 && std::string(argv[1]) == "--hull") {               // --hull OUTPUT.txt GEOMETRY MARGIN...: margin x y [mm]
    GeometryTPC g(argv[3], false);
    if (!g.IsOK()) { std::cerr << "Cannot load " << argv[3] << "\n"; return 1; }
    std::ofstream text(argv[2]);
    for (int k = 4; k < argc; ++k) {
      const TGraph hull = g.GetActiveAreaConvexHull(std::atof(argv[k]));
      for (int i = 0; i < hull.GetN(); ++i) text << std::atof(argv[k]) << " " << hull.GetX()[i] << " " << hull.GetY()[i] << "\n";
    }
    return text.good() ? 0 : 1;
  }
  if (argc < 3) { std::cerr << "Usage: " << argv[0] << " OUTPUT.root <tpcReco options>\n"; return 1; }
  const std::string outName = argv[1];
  argv[1] = argv[0];
  ConfigManager cm;
  boost::property_tree::ptree config = cm.getConfig(argc - 1, argv + 1);
  const char *lineEnv = std::getenv("PREFILTER_TPCRECO_LINE");
  const bool doLine = !(lineEnv && std::string(lineEnv) == "0");
  const char *shuEnv = std::getenv("PREFILTER_SHU_CONFIG");
  const shu::ShuConfig shuConfig = (shuEnv && *shuEnv) ? shu::ShuConfig::fromJsonFile(shuEnv) : shu::ShuConfig();

  auto source = EventSourceFactory::makeEventSourceObject(config);
  auto geometry = source->getGeometry();
  auto builder = source->getTrackBuilder();
  if (builder) builder->minTkLenghtWithHypothesis = 1e9;            // straight line only: no vertex
  const long nEvents = source->numberOfEvents();
  const long maxEvents = config.get<long>("input.readNEvents", -1);

  long partIndex = 0, nParts = 1;
  if (const char *p = std::getenv("PREFILTER_PART"))
    if (std::sscanf(p, "%ld/%ld", &partIndex, &nParts) != 2 || nParts < 1 || partIndex < 0 || partIndex >= nParts) {
      std::cerr << "PREFILTER_PART must be K/N\n"; return 1;
    }
  const long nSelected = maxEvents < 0 ? nEvents : std::min(nEvents, maxEvents);
  const long firstEntry = nSelected * partIndex / nParts, lastEntry = nSelected * (partIndex + 1) / nParts;

  TFile out(outName.c_str(), "RECREATE");
  if (out.IsZombie()) { std::cerr << "Cannot create " << outName << "\n"; return 1; }

  // ---- prefilterTree -------------------------------------------------------------------------------
  TTree t("prefilterTree", "vertex-free pre-filter (shuAnalysis denoising, most separated pixels)");
  Long64_t eventIndex, eventID, runId;
  Bool_t skipped, endsSwapped, crossOk, insideUVW;
  std::string selectedPair;
  Int_t selectedPairIndex, lit[3];
  double pairDist[3], pairDistOther[3], end2D[3][2][2], len2D[3], end3D[2][3];
  double endpointDist3D, avgEndpointDist, thirdPlaneResidual;
  double qTot, q[3], qMax[3], sumDxDQ, sumDxDQPlane[3], normDxDQ, normDxDQPlane[3], maxDx[3], maxChargeTime;
  std::vector<double> dx, dQ, dxdQ, pixTime, pixStrip;
  std::vector<int> pixPlane;
  t.Branch("eventIndex", &eventIndex, "eventIndex/L");
  t.Branch("eventID", &eventID, "eventID/L");
  t.Branch("runId", &runId, "runId/L");
  t.Branch("skipped", &skipped, "skipped/O");
  t.Branch("selectedPair", &selectedPair);
  t.Branch("selectedPairIndex", &selectedPairIndex, "selectedPairIndex/I");
  t.Branch("endsSwapped", &endsSwapped, "endsSwapped/O");          // endpoint 1 of plane A <-> endpoint 2 of plane B
  for (int i = 0; i < 3; ++i) {
    t.Branch(Form("distance%s", kPairName[i]), &pairDist[i]);
    t.Branch(Form("distance%s_otherPairing", kPairName[i]), &pairDistOther[i]);
  }
  for (int d = 0; d < 3; ++d) {
    for (int e = 0; e < 2; ++e) {
      t.Branch(Form("endpoint%d%s_time", e + 1, kPlane[d]), &end2D[d][e][0]);
      t.Branch(Form("endpoint%d%s_strip", e + 1, kPlane[d]), &end2D[d][e][1]);
    }
    t.Branch(Form("endpointDist2D_%s", kPlane[d]), &len2D[d]);
  }
  for (int e = 0; e < 2; ++e)
    for (int k = 0; k < 3; ++k) t.Branch(Form("endpoint%d_%c", e + 1, "xyz"[k]), &end3D[e][k]);
  t.Branch("crossOk", &crossOk, "crossOk/O");
  t.Branch("insideUVW", &insideUVW, "insideUVW/O");
  t.Branch("endpointDist3D", &endpointDist3D);
  t.Branch("avgEndpointDist", &avgEndpointDist);
  t.Branch("thirdPlaneResidual", &thirdPlaneResidual);
  t.Branch("clusterTotalCharge", &qTot);
  t.Branch("maxChargeTime", &maxChargeTime);
  t.Branch("sumDxDQ", &sumDxDQ);
  t.Branch("sumDxDQ_norm", &normDxDQ);
  for (int d = 0; d < 3; ++d) {
    t.Branch(Form("clusterTotalCharge%s", kPlane[d]), &q[d]);
    t.Branch(Form("maxPixelCharge%s", kPlane[d]), &qMax[d]);
    t.Branch(Form("litPixels%s", kPlane[d]), &lit[d], Form("litPixels%s/I", kPlane[d]));
    t.Branch(Form("sumDxDQ_%s", kPlane[d]), &sumDxDQPlane[d]);
    t.Branch(Form("sumDxDQ_norm_%s", kPlane[d]), &normDxDQPlane[d]);
    t.Branch(Form("maxDx_%s", kPlane[d]), &maxDx[d]);
  }
  t.Branch("pixelPlane", &pixPlane);                                // 0 = U, 1 = V, 2 = W
  t.Branch("pixelTime", &pixTime);
  t.Branch("pixelStrip", &pixStrip);
  t.Branch("dx", &dx);
  t.Branch("dQ", &dQ);
  t.Branch("dxdQ", &dxdQ);

  // ---- tpcrecoNoVertexTree ----------------------------------------------------------------------------
  TTree s("tpcrecoNoVertexTree", "TPCReco quantities without vertex");
  double rawMax, rawTot, thrMax, thrTot, clQ[3], clQTot, thrQ[3];
  Int_t rawHits, thrHits, clPix[3], thrStrips[3], thrCells[3], clPixTot;
  double lLen, lCharge, lLoss, lCosDET, lPhiDET, lCosBeam, lPhiBeam, lWidth, lStart[3], lEnd[3];
  Bool_t hasLine;
  s.Branch("eventID", &eventID, "eventID/L");
  s.Branch("rawMaxCharge", &rawMax);
  s.Branch("rawTotalCharge", &rawTot);
  s.Branch("rawHits", &rawHits, "rawHits/I");
  s.Branch("thrMaxCharge", &thrMax);
  s.Branch("thrTotalCharge", &thrTot);
  s.Branch("thrHits", &thrHits, "thrHits/I");
  s.Branch("clusterCharge", &clQTot);
  s.Branch("clusterPixels", &clPixTot, "clusterPixels/I");
  for (int d = 0; d < 3; ++d) {
    s.Branch(Form("thrCharge%s", kPlane[d]), &thrQ[d]);
    s.Branch(Form("thrStripRange%s", kPlane[d]), &thrStrips[d], Form("thrStripRange%s/I", kPlane[d]));
    s.Branch(Form("thrTimeRange%s", kPlane[d]), &thrCells[d], Form("thrTimeRange%s/I", kPlane[d]));
    s.Branch(Form("clusterCharge%s", kPlane[d]), &clQ[d]);
    s.Branch(Form("clusterPixels%s", kPlane[d]), &clPix[d], Form("clusterPixels%s/I", kPlane[d]));
  }
  s.Branch("hasLine", &hasLine, "hasLine/O");
  s.Branch("lineLength", &lLen);
  s.Branch("lineCharge", &lCharge);
  s.Branch("lineLoss", &lLoss);
  s.Branch("lineMaxProjWidth", &lWidth);
  s.Branch("lineAbsCosThetaDET", &lCosDET);
  s.Branch("linePhiDET", &lPhiDET);                                 // axis, not direction: [0, pi)
  s.Branch("lineAbsCosTheta", &lCosBeam);
  s.Branch("linePhi", &lPhiBeam);
  for (int k = 0; k < 3; ++k) {
    s.Branch(Form("lineStart_%c", "xyz"[k]), &lStart[k]);
    s.Branch(Form("lineEnd_%c", "xyz"[k]), &lEnd[k]);
  }

  const definitions::projection_type projections[3] = {definitions::projection_type::DIR_TIME_U,
                                                       definitions::projection_type::DIR_TIME_V,
                                                       definitions::projection_type::DIR_TIME_W};
  auto axisAngle = [](double phi) { while (phi < 0) phi += M_PI; while (phi >= M_PI) phi -= M_PI; return phi; };
  long nSkipped = 0, nDone = 0;
  TStopwatch filterClock; filterClock.Reset();
  for (long i = firstEntry; i < lastEntry; ++i) {
    source->loadFileEntry(i);
    auto event = source->getCurrentEvent();
    event->setHitFilterConfig(filter_type::threshold, config);
    event->setHitFilterConfig(filter_type::fraction, config);

    // ---- pre-filter ----------------------------------------------------------------------------------
    filterClock.Start(false);
    eventIndex = i;
    eventID = event->GetEventInfo().GetEventId();
    runId = event->GetEventInfo().GetRunId();
    skipped = false; endsSwapped = false; crossOk = false; insideUVW = false;
    selectedPair = ""; selectedPairIndex = -1;
    endpointDist3D = avgEndpointDist = thirdPlaneResidual = kMissing;
    qTot = sumDxDQ = 0; normDxDQ = kMissing; maxChargeTime = 0;
    dx.clear(); dQ.clear(); dxdQ.clear(); pixTime.clear(); pixStrip.clear(); pixPlane.clear();
    for (int d = 0; d < 3; ++d) {
      pairDist[d] = pairDistOther[d] = len2D[d] = kMissing;
      q[d] = qMax[d] = sumDxDQPlane[d] = maxDx[d] = 0; normDxDQPlane[d] = kMissing; lit[d] = 0;
      for (int e = 0; e < 2; ++e) for (int k = 0; k < 2; ++k) end2D[d][e][k] = kMissing;
    }
    for (int e = 0; e < 2; ++e) for (int k = 0; k < 3; ++k) end3D[e][k] = kMissing;

    shu::PlaneHistos clean;
    {
      shu::NoAddDirectoryScope noDirectory;
      shu::PlaneHistos histos;
      for (int d = 0; d < 3; ++d)
        histos[d].reset(static_cast<TH2D *>(event->get2DProjection(projections[d], filter_type::none, scale_type::mm)->Clone()));
      auto result = shu::processHistograms(histos, shuConfig.denoising);
      skipped = result.status != 0;
      clean = result.clean;
    }
    if (!skipped) {
      std::array<Ends, 3> ends;
      for (int d = 0; d < 3; ++d) {
        q[d] = shu::getTotalCharge(*clean[d]);
        lit[d] = shu::countNonZeroPixels(*clean[d]);
        qMax[d] = clean[d]->GetMaximum();
        qTot += q[d];
        const auto pixels = shu::findMostSeparatedPixels(*clean[d]);
        ends[d].p[0] = pixels.first; ends[d].p[1] = pixels.second;
        for (int e = 0; e < 2; ++e) { end2D[d][e][0] = ends[d].p[e].X(); end2D[d][e][1] = ends[d].p[e].Y(); }
        len2D[d] = (ends[d].p[0] - ends[d].p[1]).Mod();
      }
      maxChargeTime = shu::getMaxCharge_time(clean);

      // perpendicular distance of every pixel to the line endpoint1-endpoint2
      for (int d = 0; d < 3; ++d) {
        const double x1 = end2D[d][0][0], y1 = end2D[d][0][1], x2 = end2D[d][1][0], y2 = end2D[d][1][1];
        const double norm = std::hypot(x2 - x1, y2 - y1);
        for (int bx = 1; bx <= clean[d]->GetNbinsX(); ++bx)
          for (int by = 1; by <= clean[d]->GetNbinsY(); ++by) {
            const double c = clean[d]->GetBinContent(bx, by);
            if (!(c > 0)) continue;
            const double x = clean[d]->GetXaxis()->GetBinCenter(bx), y = clean[d]->GetYaxis()->GetBinCenter(by);
            // a cluster of one pixel has no line: dx = 0
            const double dist = norm > 0 ? std::abs((x2 - x1) * (y1 - y) - (x1 - x) * (y2 - y1)) / norm : 0.;
            pixPlane.push_back(d); pixTime.push_back(x); pixStrip.push_back(y);
            dx.push_back(dist); dQ.push_back(c); dxdQ.push_back(dist * c);
            sumDxDQPlane[d] += dist * c;
            maxDx[d] = std::max(maxDx[d], dist);
          }
        sumDxDQ += sumDxDQPlane[d];
        if (q[d] > 0) normDxDQPlane[d] = sumDxDQPlane[d] / q[d];
      }
      if (qTot > 0) normDxDQ = sumDxDQ / qTot;

      // best pair of planes: endpoint times, both pairings of the ends
      bool swapped[3];
      int best = 0;
      for (int k = 0; k < 3; ++k) {
        const Ends &a = ends[kPairPlanes[k][0]], &b = ends[kPairPlanes[k][1]];
        const double direct = timeDistance(a, b, false), crossed = timeDistance(a, b, true);
        swapped[k] = crossed < direct;
        pairDist[k] = std::min(direct, crossed);
        pairDistOther[k] = std::max(direct, crossed);
        if (pairDist[k] < pairDist[best]) best = k;
      }
      const int pa = kPairPlanes[best][0], pb = kPairPlanes[best][1], pc = 3 - pa - pb;
      selectedPairIndex = best; selectedPair = kPairName[best]; endsSwapped = swapped[best];
      avgEndpointDist = 0.5 * (len2D[pa] + len2D[pb]);
      crossOk = true; insideUVW = true;
      double predicted[2][2];
      for (int e = 0; e < 2; ++e) {
        const TVector2 &a = ends[pa].p[e], &b = ends[pb].p[endsSwapped ? 1 - e : e];
        TVector2 xy;
        if (!geometry->GetUVWCrossPointInMM(pa, a.Y(), pb, b.Y(), xy)) { crossOk = insideUVW = false; continue; }
        end3D[e][0] = xy.X(); end3D[e][1] = xy.Y(); end3D[e][2] = 0.5 * (a.X() + b.X());
        bool err = false;
        predicted[e][0] = end3D[e][2];
        predicted[e][1] = geometry->Cartesian2posUVW(xy, pc, err);
        // inside the active area, or closer to it than the margin
        bool inside = geometry->IsInsideActiveArea(xy);
        for (int k = 0; k < 8 && !inside; ++k)
          inside = geometry->IsInsideActiveArea(xy + TVector2(kInsideMargin * cos(k * M_PI / 4), kInsideMargin * sin(k * M_PI / 4)));
        insideUVW = insideUVW && inside;
      }
      if (crossOk) {
        endpointDist3D = std::sqrt(std::pow(end3D[0][0] - end3D[1][0], 2) + std::pow(end3D[0][1] - end3D[1][1], 2) +
                                   std::pow(end3D[0][2] - end3D[1][2], 2));
        // consistency check: mean distance of the 3D ends projected on the third plane from its own ends
        double sum[2] = {0, 0};
        for (int w = 0; w < 2; ++w)
          for (int e = 0; e < 2; ++e) {
            const TVector2 &p = ends[pc].p[w ? 1 - e : e];
            sum[w] += 0.5 * std::hypot(predicted[e][0] - p.X(), predicted[e][1] - p.Y());
          }
        thirdPlaneResidual = std::min(sum[0], sum[1]);
      }
    } else ++nSkipped;
    filterClock.Stop();
    t.Fill();

    // ---- TPCReco quantities without vertex -------------------------------------------------------------
    rawMax = event->GetMaxCharge(); rawTot = event->GetTotalCharge();
    rawHits = event->GetMultiplicity(true, -1, -1, -1, filter_type::none);
    thrMax = event->GetMaxCharge(-1, -1, -1, filter_type::threshold);
    thrTot = event->GetTotalCharge(-1, -1, -1, -1, filter_type::threshold);
    thrHits = event->GetMultiplicity(true, -1, -1, -1, filter_type::threshold);
    clQTot = 0; clPixTot = 0;
    for (int d = 0; d < 3; ++d) {
      thrQ[d] = event->GetTotalCharge(d, -1, -1, -1, filter_type::threshold);
      const auto range = event->GetSignalRange(d, filter_type::threshold); // time min, max, strip min, max
      thrCells[d] = std::get<0>(range) < 0 ? 0 : std::get<1>(range) - std::get<0>(range) + 1;
      thrStrips[d] = std::get<2>(range) < 0 ? 0 : std::get<3>(range) - std::get<2>(range) + 1;
      clQ[d] = 0; clPix[d] = 0;
    }
    hasLine = false;
    lLen = lCharge = lLoss = lCosDET = lPhiDET = lCosBeam = lPhiBeam = lWidth = kMissing;
    for (int k = 0; k < 3; ++k) lStart[k] = lEnd[k] = kMissing;
    if (doLine && builder) {
      const Track3D &track = source->getRecoEvent();
      for (int d = 0; d < 3; ++d) {
        clQ[d] = shu::getTotalCharge(builder->getCluster2D(d));
        clPix[d] = shu::countNonZeroPixels(builder->getCluster2D(d));
        clQTot += clQ[d]; clPixTot += clPix[d];
      }
      if (!track.getSegments().empty()) {
        if (track.getSegments().size() != 1) { std::cerr << "Unexpected number of segments: the hypothesis fit was not off\n"; return 1; }
        const TrackSegment3D &segment = track.getSegments().front();
        const TVector3 tangent = segment.getTangent();
        hasLine = true;
        lLen = track.getLength(); lCharge = track.getIntegratedCharge(lLen); lLoss = track.getLoss();
        lWidth = segment.getMaxProjWidth();
        lCosDET = std::abs(tangent.Z()); lPhiDET = axisAngle(tangent.Phi());
        lCosBeam = std::abs(tangent.X()); lPhiBeam = axisAngle(std::atan2(-tangent.Z(), tangent.Y())); // as tpcReco
        for (int k = 0; k < 3; ++k) { lStart[k] = segment.getStart()[k]; lEnd[k] = segment.getEnd()[k]; }
      }
    }
    s.Fill();
    ++nDone;
  }
  out.cd();
  t.Write(); s.Write();
  out.Close();
  std::cout << "PREFILTER events in the chunk: " << nEvents << ", processed: " << nDone << ", skipped: " << nSkipped
            << ", pre-filter time: " << (nDone ? 1000. * filterClock.RealTime() / nDone : 0.) << " ms/event\n"
            << "PREFILTER output: " << outName << std::endl;
  return 0;
}
