// prefilter_scan.cpp - the pre-filter (prefilter.cpp) for MANY denoising settings in one pass over the events.
// The event is read once; threshold, largest island and most separated pixels are repeated for every setting.
// The default setting must give exactly the numbers of prefilter.cpp (checked by scan_check in tune.py).
//
// Usage: prefilter_scan OUTPUT.root <tpcReco options>
//   PREFILTER_SCAN="NAME=nSigma:islandFraction:firstTimeBin[:connect],..."   connect 4 (default) or 8 neighbours
//   PREFILTER_PART=K/N      only part K of the events
//   PREFILTER_SCAN_FULL=1   all branches of prefilterTree of prefilter.cpp, also the pixels (used by run_data.sh and run_mc.sh)
// Output: one tree per setting (names as in PREFILTER_SCAN) with the branches needed by third_plane.py and the cuts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include <TFile.h>
#include <TH2D.h>
#include <TTree.h>
#include <TVector2.h>
#include "TPCReco/ConfigManager.h"
#include "TPCReco/EventSourceFactory.h"
#include "TPCReco/EventTPC.h"
#include "TPCReco/GeometryTPC.h"

namespace {
constexpr double kMissing = -999.;
const char *kPlane[3] = {"U", "V", "W"};
const char *kPairName[3] = {"UV", "UW", "VW"};
constexpr int kPairPlanes[3][2] = {{0, 1}, {0, 2}, {1, 2}};

struct Setting { std::string name; double nSigma, fraction; int first, connect; };
struct Map {                                  // one projection: x = time bin, y = strip bin
  int nx, ny; std::vector<double> c, xc, yc;
  double at(int x, int y) const { return c[size_t(x) * ny + y]; }
};
struct Pixel { int x, y; double q; };

struct Row {                                  // one output tree
  std::unique_ptr<TTree> t;
  Long64_t eventID; Bool_t skipped, endsSwapped, crossOk; Int_t pair, lit[3];
  double dist[3], other[3], e2[3][2][2], len[3], e3[2][3], L3, avg, res, q[3], qMax[3], qTot, norm, rms;
  Long64_t eventIndex, runId; Bool_t inside; std::string pairName; double maxTime, sum, sumP[3], normP[3], maxDx[3];
  std::vector<int> pp; std::vector<double> pt, ps, dx, dQ, dxdQ;
};

// threshold = mean + n sigma, then the largest island above fraction * maximum; as shu::processHistograms
std::vector<Pixel> clean(const Map &m, double thr, double fraction, int connect, bool &ok) {
  double top = -1e300;
  for (double v : m.c) top = std::max(top, v < thr ? 0. : v);
  const double cut = fraction * top;
  std::vector<char> seen(m.c.size(), 0);
  std::vector<int> best, island, todo; std::vector<std::vector<int>> islands;
  auto good = [&](int i) { const double v = m.c[i] < thr ? 0. : m.c[i]; return !seen[i] && v > cut; };
  ok = false;
  for (int s = 0; s < int(m.c.size()); ++s) {
    if (!good(s)) continue;
    island.clear(); todo.assign(1, s);
    while (!todo.empty()) {
      const int i = todo.back(); todo.pop_back();
      if (!good(i)) continue;
      seen[i] = 1; island.push_back(i);
      const int x = i / m.ny, y = i % m.ny;
      for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) {
        if ((!dx && !dy) || (connect == 4 && dx && dy)) continue;
        const int a = x + dx, b = y + dy;
        if (a < 0 || b < 0 || a >= m.nx || b >= m.ny || (dx > 0 && a == m.nx - 1) || (dy > 0 && b == m.ny - 1)) continue;     // last bins as in the original
        todo.push_back(a * m.ny + b);
      }
    }
    ok = true;
    islands.push_back(island);
  }
  // the same std::sort as in removeSmallIslands(): the same choice among islands of equal size
  std::sort(islands.begin(), islands.end(), [](const auto &a, const auto &b) { return a.size() < b.size(); });
  if (!islands.empty()) best = islands.back();
  std::sort(best.begin(), best.end());         // order of the loops of the original: time, then strip
  std::vector<Pixel> out;
  for (int i : best) if (m.c[i] > 0) out.push_back({i / m.ny, i % m.ny, m.c[i]});
  return out;
}

double timeDistance(const double a[2][2], const double b[2][2], bool swapped) {
  return std::hypot(a[0][0] - b[swapped][0], a[1][0] - b[!swapped][0]);
}
} // namespace

int main(int argc, char **argv) {
  const char *list = std::getenv("PREFILTER_SCAN");
  if (argc < 3 || !list) { std::cerr << "Usage: PREFILTER_SCAN=NAME=nSigma:fraction:first[:connect],... prefilter_scan OUTPUT.root <tpcReco options>\n"; return 1; }
  std::vector<Setting> settings;
  { std::stringstream s(list); std::string w;
    while (std::getline(s, w, ',')) {
      Setting x; x.connect = 4; const auto p = w.find('='); x.name = w.substr(0, p);
      if (p == std::string::npos || std::sscanf(w.c_str() + p + 1, "%lf:%lf:%d:%d", &x.nSigma, &x.fraction, &x.first, &x.connect) < 3) { std::cerr << "bad setting " << w << "\n"; return 1; }
      settings.push_back(x);
    } }
  const std::string outName = argv[1]; argv[1] = argv[0];
  ConfigManager cm; auto config = cm.getConfig(argc - 1, argv + 1);
  auto source = EventSourceFactory::makeEventSourceObject(config);
  auto geometry = source->getGeometry();
  const long nEvents = source->numberOfEvents(), maxEvents = config.get<long>("input.readNEvents", -1);
  long part = 0, nParts = 1;
  if (const char *p = std::getenv("PREFILTER_PART")) if (std::sscanf(p, "%ld/%ld", &part, &nParts) != 2 || nParts < 1 || part < 0 || part >= nParts) return 1;
  const long nSel = maxEvents < 0 ? nEvents : std::min(nEvents, maxEvents), first = nSel * part / nParts, last = nSel * (part + 1) / nParts;
  TFile out(outName.c_str(), "RECREATE");
  const char *fullEnv = std::getenv("PREFILTER_SCAN_FULL"); const bool full = fullEnv && std::string(fullEnv) == "1";
  std::vector<std::unique_ptr<Row>> rows;
  for (const auto &s : settings) {
    auto r = std::make_unique<Row>(); r->t = std::make_unique<TTree>(s.name.c_str(), Form("nSigma %g island %g first %d connect %d", s.nSigma, s.fraction, s.first, s.connect));
    TTree &t = *r->t;
    t.Branch("eventID", &r->eventID, "eventID/L"); t.Branch("skipped", &r->skipped, "skipped/O"); t.Branch("selectedPairIndex", &r->pair, "selectedPairIndex/I");
    t.Branch("endsSwapped", &r->endsSwapped, "endsSwapped/O"); t.Branch("crossOk", &r->crossOk, "crossOk/O");
    for (int i = 0; i < 3; ++i) { t.Branch(Form("distance%s", kPairName[i]), &r->dist[i]); t.Branch(Form("distance%s_otherPairing", kPairName[i]), &r->other[i]); }
    for (int d = 0; d < 3; ++d) {
      for (int e = 0; e < 2; ++e) { t.Branch(Form("endpoint%d%s_time", e + 1, kPlane[d]), &r->e2[d][e][0]); t.Branch(Form("endpoint%d%s_strip", e + 1, kPlane[d]), &r->e2[d][e][1]); }
      t.Branch(Form("endpointDist2D_%s", kPlane[d]), &r->len[d]); t.Branch(Form("clusterTotalCharge%s", kPlane[d]), &r->q[d]);
      t.Branch(Form("maxPixelCharge%s", kPlane[d]), &r->qMax[d]); t.Branch(Form("litPixels%s", kPlane[d]), &r->lit[d], Form("litPixels%s/I", kPlane[d]));
    }
    for (int e = 0; e < 2; ++e) for (int k = 0; k < 3; ++k) t.Branch(Form("endpoint%d_%c", e + 1, "xyz"[k]), &r->e3[e][k]);
    t.Branch("endpointDist3D", &r->L3); t.Branch("avgEndpointDist", &r->avg); t.Branch("thirdPlaneResidual", &r->res);
    t.Branch("clusterTotalCharge", &r->qTot); t.Branch("sumDxDQ_norm", &r->norm); t.Branch("widthRMS", &r->rms);
    if (full) {
      t.Branch("eventIndex", &r->eventIndex, "eventIndex/L"); t.Branch("runId", &r->runId, "runId/L"); t.Branch("selectedPair", &r->pairName); t.Branch("insideUVW", &r->inside, "insideUVW/O");
      t.Branch("maxChargeTime", &r->maxTime); t.Branch("sumDxDQ", &r->sum);
      for (int d = 0; d < 3; ++d) { t.Branch(Form("sumDxDQ_%s", kPlane[d]), &r->sumP[d]); t.Branch(Form("sumDxDQ_norm_%s", kPlane[d]), &r->normP[d]); t.Branch(Form("maxDx_%s", kPlane[d]), &r->maxDx[d]); }
      t.Branch("pixelPlane", &r->pp); t.Branch("pixelTime", &r->pt); t.Branch("pixelStrip", &r->ps); t.Branch("dx", &r->dx); t.Branch("dQ", &r->dQ); t.Branch("dxdQ", &r->dxdQ);
    }
    rows.push_back(std::move(r));
  }
  const definitions::projection_type proj[3] = {definitions::projection_type::DIR_TIME_U, definitions::projection_type::DIR_TIME_V, definitions::projection_type::DIR_TIME_W};
  for (long i = first; i < last; ++i) {
    source->loadFileEntry(i); auto event = source->getCurrentEvent();
    std::array<Map, 3> maps;
    for (int d = 0; d < 3; ++d) {
      auto h = event->get2DProjection(proj[d], filter_type::none, scale_type::mm); Map &m = maps[d];
      m.nx = h->GetNbinsX(); m.ny = h->GetNbinsY(); m.c.resize(size_t(m.nx) * m.ny); m.xc.resize(m.nx); m.yc.resize(m.ny);
      for (int x = 0; x < m.nx; ++x) { m.xc[x] = h->GetXaxis()->GetBinCenter(x + 1); for (int y = 0; y < m.ny; ++y) m.c[size_t(x) * m.ny + y] = h->GetBinContent(x + 1, y + 1); }
      for (int y = 0; y < m.ny; ++y) m.yc[y] = h->GetYaxis()->GetBinCenter(y + 1);
    }
    for (size_t k = 0; k < settings.size(); ++k) {
      const Setting &s = settings[k]; Row &r = *rows[k];
      r.eventID = event->GetEventInfo().GetEventId(); r.skipped = r.endsSwapped = r.crossOk = false; r.pair = -1;
      r.L3 = r.avg = r.res = r.norm = r.rms = kMissing; r.qTot = 0;
      for (int d = 0; d < 3; ++d) { r.dist[d] = r.other[d] = r.len[d] = kMissing; r.q[d] = r.qMax[d] = 0; r.lit[d] = 0; for (int e = 0; e < 2; ++e) r.e2[d][e][0] = r.e2[d][e][1] = kMissing; }
      for (int e = 0; e < 2; ++e) for (int j = 0; j < 3; ++j) r.e3[e][j] = kMissing;
      double sum1 = 0, sum2 = 0;
      r.eventIndex = i; r.runId = event->GetEventInfo().GetRunId(); r.inside = false; r.pairName = ""; r.maxTime = r.sum = 0;
      r.pp.clear(); r.pt.clear(); r.ps.clear(); r.dx.clear(); r.dQ.clear(); r.dxdQ.clear();
      for (int d = 0; d < 3; ++d) { r.sumP[d] = r.maxDx[d] = 0; r.normP[d] = kMissing; }
      std::vector<double> inTime(maps[0].nx, 0.);
      for (int d = 0; d < 3; ++d) {
        const Map &m = maps[d]; double sum = 0, n = 0, sq = 0;
        for (int x = s.first - 1; x < m.nx; ++x) for (int y = 0; y < m.ny; ++y) { sum += m.at(x, y); ++n; }
        const double mean = sum / n;
        for (int x = s.first - 1; x < m.nx; ++x) for (int y = 0; y < m.ny; ++y) { const double v = m.at(x, y) - mean; sq += v * v; }
        bool ok; const auto px = clean(m, mean + s.nSigma * std::sqrt(sq / (n - 1)), s.fraction, s.connect, ok);
        if (!ok) { r.skipped = true; continue; }
        double best = -1; size_t a = 0, b = 0;
        for (size_t p = 0; p + 1 < px.size(); ++p) for (size_t q = p + 1; q < px.size(); ++q) {
          const double w = std::sqrt(std::pow(m.xc[px[q].x] - m.xc[px[p].x], 2) + std::pow(m.yc[px[q].y] - m.yc[px[p].y], 2));
          if (w > best) { best = w; a = p; b = q; }
        }
        if (px.size() < 2) { for (int e = 0; e < 2; ++e) r.e2[d][e][0] = r.e2[d][e][1] = 0; }
        else for (int e = 0; e < 2; ++e) { const Pixel &p = px[e ? b : a]; r.e2[d][e][0] = m.xc[p.x]; r.e2[d][e][1] = m.yc[p.y]; }
        const double x1 = r.e2[d][0][0], y1 = r.e2[d][0][1], x2 = r.e2[d][1][0], y2 = r.e2[d][1][1], len = std::hypot(x2 - x1, y2 - y1);
        r.len[d] = len; r.lit[d] = px.size();
        for (const Pixel &p : px) {
          const double w = len > 0 ? std::abs((x2 - x1) * (y1 - m.yc[p.y]) - (x1 - m.xc[p.x]) * (y2 - y1)) / len : 0.;
          r.q[d] += p.q; r.qMax[d] = std::max(r.qMax[d], p.q); sum1 += w * p.q; sum2 += w * w * p.q;
          if (full) { r.pp.push_back(d); r.pt.push_back(m.xc[p.x]); r.ps.push_back(m.yc[p.y]); r.dx.push_back(w); r.dQ.push_back(p.q); r.dxdQ.push_back(w * p.q);
                      r.sumP[d] += w * p.q; r.maxDx[d] = std::max(r.maxDx[d], w); inTime.at(p.x) += p.q; }
        }
        r.qTot += r.q[d]; if (r.q[d] > 0) r.normP[d] = r.sumP[d] / r.q[d];
      }
      if (!r.skipped) {
        r.sum = sum1; r.maxTime = *std::max_element(inTime.begin(), inTime.end());
        r.norm = sum1 / r.qTot; r.rms = std::sqrt(sum2 / r.qTot);
        bool sw[3]; int best = 0;
        for (int p = 0; p < 3; ++p) {
          const auto &a = r.e2[kPairPlanes[p][0]], &b = r.e2[kPairPlanes[p][1]]; const double direct = timeDistance(a, b, false), cross = timeDistance(a, b, true);
          sw[p] = cross < direct; r.dist[p] = std::min(direct, cross); r.other[p] = std::max(direct, cross); if (r.dist[p] < r.dist[best]) best = p;
        }
        const int pa = kPairPlanes[best][0], pb = kPairPlanes[best][1], pc = 3 - pa - pb;
        r.pair = best; r.endsSwapped = sw[best]; r.avg = 0.5 * (r.len[pa] + r.len[pb]); r.crossOk = r.inside = true; r.pairName = kPairName[best]; double pred[2][2];
        for (int e = 0; e < 2; ++e) {
          const double *a = r.e2[pa][e], *b = r.e2[pb][sw[best] ? 1 - e : e]; TVector2 xy;
          if (!geometry->GetUVWCrossPointInMM(pa, a[1], pb, b[1], xy)) { r.crossOk = r.inside = false; continue; }
          r.e3[e][0] = xy.X(); r.e3[e][1] = xy.Y(); r.e3[e][2] = 0.5 * (a[0] + b[0]); bool err = false; pred[e][0] = r.e3[e][2]; pred[e][1] = geometry->Cartesian2posUVW(xy, pc, err);
          bool in = geometry->IsInsideActiveArea(xy);      // or closer to it than 5 mm, as kInsideMargin of prefilter.cpp
          for (int k = 0; k < 8 && !in; ++k) in = geometry->IsInsideActiveArea(xy + TVector2(5. * cos(k * M_PI / 4), 5. * sin(k * M_PI / 4)));
          r.inside = r.inside && in;
        }
        if (r.crossOk) {
          r.L3 = std::sqrt(std::pow(r.e3[0][0] - r.e3[1][0], 2) + std::pow(r.e3[0][1] - r.e3[1][1], 2) + std::pow(r.e3[0][2] - r.e3[1][2], 2));
          double sum[2] = {0, 0};
          for (int w = 0; w < 2; ++w) for (int e = 0; e < 2; ++e) { const double *p = r.e2[pc][w ? 1 - e : e]; sum[w] += 0.5 * std::hypot(pred[e][0] - p[0], pred[e][1] - p[1]); }
          r.res = std::min(sum[0], sum[1]);
        }
      }
      r.t->Fill();
    }
  }
  out.cd(); for (auto &r : rows) { r->t->Write(); r->t.reset(); } out.Close();
  std::cout << "PREFILTER_SCAN events " << last - first << " settings " << settings.size() << std::endl;
}
