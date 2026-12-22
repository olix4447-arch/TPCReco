////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 4: pipeline control, reprojection,
// visualization and I/O (see ShuPipeline.h)
////////////////////////////////////////////////////////////////////////////////
#include <chrono>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <stdexcept>

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TMath.h>
#include <TTree.h>
#include <TVirtualPad.h>

#include "TPCReco/ShuPipeline.h"
#include "TPCReco/EventTPC.h"
#include "TPCReco/EventInfo.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/TrackSegment3D.h"
#include "TPCReco/CommonDefinitions.h"
#include "TPCReco/colorText.h"

namespace shu {

namespace {

/// seed of one event from (seed, runId, eventId) (splitmix64 mixing); never 0 (TRandom3: 0 = random seed)
unsigned int eventSeed(unsigned int seed, long runId, long eventId){
  uint64_t x = seed;
  x ^= static_cast<uint64_t>(runId)*0x9E3779B97F4A7C15ULL;
  x ^= static_cast<uint64_t>(eventId) + 0x632BE59BD9B4E019ULL + (x<<6) + (x>>2);
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  x ^= x >> 31;
  unsigned int aSeed = static_cast<unsigned int>(x & 0xFFFFFFFFULL);
  return aSeed ? aSeed : 1;
}

/// value of the 6 points of a plane before any reconstruction (original: pointsU_Save initialisation)
PlanePoints::Tuple emptyPointsTuple(){
  const TVector2 v(-12345.6, -12345.6);
  return std::make_tuple(v, v, v, v, v, v);
}

/// a marker for one 2D point (getPoints of the original); owned by the pad
TGraph * makePointGraph(const TVector2 & aPoint, int aColor){
  TGraph *aGraph = new TGraph(1);
  aGraph->SetPoint(0, aPoint.X(), aPoint.Y());
  aGraph->SetMarkerStyle(2);
  aGraph->SetMarkerSize(1.5);
  aGraph->SetMarkerColor(aColor);
  aGraph->SetBit(TObject::kCanDelete);
  return aGraph;
}

} // anonymous namespace

////////////////////////////////////////////////////////////////////////////////
ShuPipeline::ShuPipeline(const ShuConfig & aConfig) : myConfig(aConfig) {

  // original: TRandom3 rand2(time(NULL)), one generator for the whole run
  mySeed = myConfig.random.seed ? myConfig.random.seed : static_cast<unsigned int>(time(NULL));
  myRandom.SetSeed(mySeed);
}
////////////////////////////////////////////////////////////////////////////////
const ShuEventResult & ShuPipeline::reconstruct(EventTPC & aEvent, const TVector3 * externalVertex){

  NoAddDirectoryScope noDirectory;
  myResult = ShuEventResult();
  myResult.processed = true;

  // TIME
  const eventraw::EventInfo & info = aEvent.GetEventInfo();
  myResult.runId = info.GetRunId();
  myResult.eventId = info.GetEventId();
  myResult.unixTimeSec = std::chrono::duration_cast<std::chrono::duration<long double> >(
                           tpcreco::eventAbsoluteTime(info).time_since_epoch()).count();
  if(myConfig.random.perEventSeed) myRandom.SetSeed(eventSeed(mySeed, myResult.runId, myResult.eventId));

  // GET HISTS: raw (pedestal subtracted) strip vs time projections in mm
  PlaneHistos histos;
  histos[definitions::projection_type::DIR_U] = aEvent.get2DProjection(definitions::projection_type::DIR_TIME_U, filter_type::none, scale_type::mm);
  histos[definitions::projection_type::DIR_V] = aEvent.get2DProjection(definitions::projection_type::DIR_TIME_V, filter_type::none, scale_type::mm);
  histos[definitions::projection_type::DIR_W] = aEvent.get2DProjection(definitions::projection_type::DIR_TIME_W, filter_type::none, scale_type::mm);
  // NEW: raw charge of the unprocessed projections (the original raw_* are computed later, on the masks)
  myResult.rawInput_max_charge = getMaxCharge_time(histos);
  myResult.rawInput_total_charge = getTotalCharge_UVW(histos);

  // CLEAN HISTS (MODULE 1); histos hold the island masks afterwards
  DenoisingResult denoised = processHistograms(histos, myConfig.denoising);
  myResult.clean = denoised.clean;
  if(denoised.status==-100){ // no island in at least one plane
    myResult.skipped = true;
    if(myConfig.verbose>0) print(std::cout, myResult, myConfig.verbose);
    return myResult;
  }
  myResult.cluster_total_charge = getTotalCharge_UVW(myResult.clean);

  // hybrid: the external vertex projected to each plane (X = time [mm] = Z, Y = strip position [mm])
  if(externalVertex && !myGeometryPtr) throw std::logic_error("shu::ShuPipeline: geometry not set");
  std::array<TVector2, 3> vertexSeeds;
  const bool seed2D = externalVertex && myConfig.hybrid.seed2DFits;
  if(externalVertex){
    myResult.vertexSource = 1;
    myResult.tpcrecoVertex = *externalVertex;
    for(int iDir=definitions::projection_type::DIR_U; iDir<=definitions::projection_type::DIR_W; ++iDir){
      bool errFlag = false;
      const double stripPos = myGeometryPtr->Cartesian2posUVW(externalVertex->X(), externalVertex->Y(), iDir, errFlag);
      vertexSeeds[iDir] = TVector2(externalVertex->Z(), stripPos);
    }
  }

  // RECONSTRUCT (MODULE 2): U, V, W in this order (one random stream, as in the original)
  for(int iDir=definitions::projection_type::DIR_U; iDir<=definitions::projection_type::DIR_W; ++iDir){
    myResult.planes[iDir] = findImprovedMinima4(*myResult.clean[iDir], myRandom, myConfig.track2D,
                                                seed2D ? &vertexSeeds[iDir] : nullptr);
  }
  myResult.beamTrigger = hasTriggerInYRange(*myResult.clean[definitions::projection_type::DIR_U],
                                            myConfig.trigger.beamTriggerYCenter, myConfig.trigger.beamTriggerYWidth);

  // Convert to XYZ (MODULE 3)
  if(!myGeometryPtr) throw std::logic_error("shu::ShuPipeline: geometry not set");
  myResult.event3D = build3D(myResult.planes, *myGeometryPtr, myConfig.geometry3D);
  if(externalVertex && myConfig.hybrid.vertex3D=="tpcreco"){
    replaceVertex(myResult.event3D, *externalVertex, myConfig.geometry3D);
  }

  // SAVE: event quantities in the order of the original
  myResult.raw_max_charge = getMaxCharge_time(histos);     // on the masks (original definition)
  myResult.raw_total_charge = getTotalCharge_UVW(histos);
  myResult.cluster_max_charge = getMaxCharge_time(myResult.clean);
  myResult.cluster_total_charge = getTotalCharge_UVW(myResult.clean);
  for(int iDir=definitions::projection_type::DIR_U; iDir<=definitions::projection_type::DIR_W; ++iDir){
    std::vector<double> res = chargeDistribution(*myResult.clean[iDir], myResult.planes[iDir]);
    myResult.chargeCarbon[iDir] = res[0];
    myResult.chargeAlpha[iDir] = res[1];
  }
  for(int iDir=definitions::projection_type::DIR_U; iDir<=definitions::projection_type::DIR_W; ++iDir){
    myResult.litPixels[iDir] = countNonZeroPixels(*myResult.clean[iDir]);
  }
  if(myConfig.verbose>0) print(std::cout, myResult, myConfig.verbose);
  return myResult;
}
////////////////////////////////////////////////////////////////////////////////
Track3D ShuPipeline::makeTrack3D(const ShuEventResult & aResult, const std::vector<TH2D> & recHits) const {

  Track3D aTrack;
  if(!aResult.processed || aResult.skipped) return aTrack;

  TrackSegment3D alphaSegment;
  alphaSegment.setGeometry(myGeometryPtr);
  alphaSegment.setStartEnd(aResult.event3D.vertex, aResult.event3D.alphaEnd);
  alphaSegment.setRecHits(recHits);
  alphaSegment.setPID(pid_type::ALPHA);
  aTrack.addSegment(alphaSegment);

  TrackSegment3D carbonSegment;
  carbonSegment.setGeometry(myGeometryPtr);
  carbonSegment.setStartEnd(aResult.event3D.vertex, aResult.event3D.carbonEnd);
  carbonSegment.setRecHits(recHits);
  carbonSegment.setPID(pid_type::CARBON_12);
  aTrack.addSegment(carbonSegment);
  return aTrack;
}
////////////////////////////////////////////////////////////////////////////////
std::array<TLine, 6> ShuPipeline::reProject(const TVector3 & alpha, const TVector3 & carbon, const TVector3 & vertex,
                                            const GeometryTPC & aGeometry){
  bool flag;
  using definitions::projection_type;
  double u_vertex = aGeometry.Cartesian2posUVW(vertex.X(), vertex.Y(), projection_type::DIR_U, flag);
  double u_long   = aGeometry.Cartesian2posUVW(alpha.X(),  alpha.Y(),  projection_type::DIR_U, flag);
  double u_short  = aGeometry.Cartesian2posUVW(carbon.X(), carbon.Y(), projection_type::DIR_U, flag);

  double v_vertex = aGeometry.Cartesian2posUVW(vertex.X(), vertex.Y(), projection_type::DIR_V, flag);
  double v_long   = aGeometry.Cartesian2posUVW(alpha.X(),  alpha.Y(),  projection_type::DIR_V, flag);
  double v_short  = aGeometry.Cartesian2posUVW(carbon.X(), carbon.Y(), projection_type::DIR_V, flag);

  double w_vertex = aGeometry.Cartesian2posUVW(vertex.X(), vertex.Y(), projection_type::DIR_W, flag);
  double w_long   = aGeometry.Cartesian2posUVW(alpha.X(),  alpha.Y(),  projection_type::DIR_W, flag);
  double w_short  = aGeometry.Cartesian2posUVW(carbon.X(), carbon.Y(), projection_type::DIR_W, flag);

  return {TLine(vertex.Z(), u_vertex, carbon.Z(), u_short), TLine(vertex.Z(), u_vertex, alpha.Z(), u_long),
          TLine(vertex.Z(), v_vertex, carbon.Z(), v_short), TLine(vertex.Z(), v_vertex, alpha.Z(), v_long),
          TLine(vertex.Z(), w_vertex, carbon.Z(), w_short), TLine(vertex.Z(), w_vertex, alpha.Z(), w_long)};
}
////////////////////////////////////////////////////////////////////////////////
void ShuPipeline::setROI(TH2D & hist) const {

  const VisualizationConfig & cfg = myConfig.visualization;
  std::unique_ptr<TH1D> projX(hist.ProjectionX(uniqueProjectionName("roiX").c_str()));  // unique: see uniqueProjectionName()
  std::unique_ptr<TH1D> projY(hist.ProjectionY(uniqueProjectionName("roiY").c_str()));
  double maxX = projX->GetMaximum() * cfg.roiFraction;
  double maxY = projY->GetMaximum() * cfg.roiFraction;
  int xMin = projX->FindFirstBinAbove(maxX);
  int xMax = projX->FindLastBinAbove(maxX);
  int yMin = projY->FindFirstBinAbove(maxY);
  int yMax = projY->FindLastBinAbove(maxY);
  hist.GetXaxis()->SetRange(std::max(1, xMin - cfg.roiMarginX), std::min(hist.GetNbinsX(), xMax + cfg.roiMarginX));
  hist.GetYaxis()->SetRange(std::max(1, yMin - cfg.roiMarginY), std::min(hist.GetNbinsY(), yMax + cfg.roiMarginY));
  hist.GetXaxis()->SetRange(cfg.roiXFirst, cfg.roiXLast); // the original overrides the X range
}
////////////////////////////////////////////////////////////////////////////////
void ShuPipeline::drawEvent(TCanvas & aCanvas, const ShuEventResult & aResult) const {

  NoAddDirectoryScope noDirectory;
  aCanvas.Clear();
  aCanvas.Divide(3,2);
  if(!aResult.processed) return;

  std::array<TLine, 6> lines;
  const bool hasTrack = !aResult.skipped && myGeometryPtr;
  if(hasTrack) lines = reProject(aResult.event3D.alphaEnd, aResult.event3D.carbonEnd, aResult.event3D.vertex, *myGeometryPtr);

  for(int iDir=definitions::projection_type::DIR_U; iDir<=definitions::projection_type::DIR_W; ++iDir){
    if(!aResult.clean[iDir]) continue;
    TH2D *hClean = static_cast<TH2D*>(aResult.clean[iDir]->Clone());
    hClean->SetDirectory(nullptr);
    hClean->SetBit(TObject::kCanDelete);
    setROI(*hClean);
    aCanvas.cd(iDir+1);
    hClean->Draw(myConfig.visualization.drawOption.c_str());
    if(hasTrack){
      const PlanePoints & points = aResult.planes[iDir];
      makePointGraph(points.vertex, kRed)->Draw("P same");
      makePointGraph(points.alphaEnd, kMagenta)->Draw("P same");
      makePointGraph(points.carbonEnd, kBlue)->Draw("P same");
      if(iDir==definitions::projection_type::DIR_U) makePointGraph(points.maxima, kBlack)->Draw("P same"); // as the original
      TLine *shortLine = new TLine(lines[2*iDir]);   // vertex -> carbon end
      TLine *longLine = new TLine(lines[2*iDir+1]);  // vertex -> alpha end
      shortLine->SetLineColor(kRed);
      longLine->SetLineColor(kGreen);
      shortLine->SetLineWidth(2);
      longLine->SetLineWidth(2);
      shortLine->SetBit(TObject::kCanDelete);
      longLine->SetBit(TObject::kCanDelete);
      shortLine->Draw("same");
      longLine->Draw("same");
    }
    // time projection of the clean cluster (in the ROI, as in the original)
    aCanvas.cd(iDir+4);
    TH1D *hTime = hClean->ProjectionX(uniqueProjectionName("drawTime").c_str());
    hTime->SetDirectory(nullptr);
    hTime->SetBit(TObject::kCanDelete);
    hTime->Draw(myConfig.visualization.drawOption.c_str());
  }
  aCanvas.Modified();
  aCanvas.Update();
}
////////////////////////////////////////////////////////////////////////////////
void ShuPipeline::print(std::ostream & out, const ShuEventResult & aResult, int verbose){

  if(verbose<=0 || !aResult.processed) return;
  const Event3D & e3D = aResult.event3D;
  if(verbose==1){
    out<<KBLU<<"shuAnalysis: "<<RST<<"run "<<aResult.runId<<" event "<<aResult.eventId;
    if(aResult.skipped) out<<KRED<<" skipped (no charge island in a plane)"<<RST<<std::endl;
    else out<<" pair "<<planePairName(e3D.selectedPair)
            <<", alpha "<<(e3D.alphaEnd-e3D.vertex).Mag()<<" mm, carbon "<<(e3D.carbonEnd-e3D.vertex).Mag()<<" mm"
            <<(e3D.isFlipped ? ", flipped" : "")
            <<(aResult.vertexSource==1 ? ", TPCReco vertex" : "")<<std::endl;
    return;
  }
  // verbose>=2: printout of the print mode of the original
  if(aResult.skipped){
    out<<"run "<<aResult.runId<<" event "<<aResult.eventId<<": CAUGHT NO ISLANDS - skipped"<<std::endl;
    return;
  }
  const char *planeNames[3] = {"U", "V", "W"};
  for(int iDir=0; iDir<3; ++iDir){
    const PlanePoints & p = aResult.planes[iDir];
    out<<planeNames[iDir]<<" Plane Points:"<<std::endl
       <<"  Point 0: ("<<p.vertex.X()<<", "<<p.vertex.Y()<<")"<<std::endl
       <<"  Point 1: ("<<p.alphaEnd.X()<<", "<<p.alphaEnd.Y()<<")"<<std::endl
       <<"  Point 2: ("<<p.carbonEnd.X()<<", "<<p.carbonEnd.Y()<<")"<<std::endl
       <<"  Point 3: ("<<p.maxima.X()<<", "<<p.maxima.Y()<<")"<<std::endl;
  }
  out<<"beamtrig = "<<aResult.beamTrigger<<std::endl;
  out<<"distanceUV = "<<e3D.pairDistance[PAIR_UV]<<std::endl
     <<"distanceVW = "<<e3D.pairDistance[PAIR_VW]<<std::endl
     <<"distanceUW = "<<e3D.pairDistance[PAIR_UW]<<std::endl
     <<"closestPair = "<<planePairName(e3D.selectedPair)<<std::endl;
  out<<"eventID = "<<aResult.eventId<<std::endl
     <<"runId_saved = "<<aResult.runId<<std::endl
     <<"raw_max_charge       = "<<aResult.raw_max_charge<<std::endl
     <<"raw_total_charge     = "<<aResult.raw_total_charge<<std::endl
     <<"cluster_max_charge   = "<<aResult.cluster_max_charge<<std::endl
     <<"cluster_total_charge = "<<aResult.cluster_total_charge<<std::endl;
  for(int iDir=0; iDir<3; ++iDir){
    out<<"chargeCarbon"<<planeNames[iDir]<<" = "<<aResult.chargeCarbon[iDir]<<std::endl
       <<"chargeAlpha"<<planeNames[iDir]<<" = "<<aResult.chargeAlpha[iDir]<<std::endl;
  }
  out<<"chi2pdof1 = "<<e3D.chi2pdof1<<std::endl
     <<"chi2pdof2 = "<<e3D.chi2pdof2<<std::endl;
  for(int iDir=0; iDir<3; ++iDir) out<<"totalNumberLitPixels"<<planeNames[iDir]<<" = "<<aResult.litPixels[iDir]<<std::endl;
  out<<"vVertex = "<<e3D.vertex.X()<<" , "<<e3D.vertex.Y()<<" , "<<e3D.vertex.Z()<<std::endl
     <<"vCarbon = "<<e3D.carbonEnd.X()<<" , "<<e3D.carbonEnd.Y()<<" , "<<e3D.carbonEnd.Z()<<std::endl
     <<"vAlpha = "<<e3D.alphaEnd.X()<<" , "<<e3D.alphaEnd.Y()<<" , "<<e3D.alphaEnd.Z()<<std::endl;
  // alpha direction in the beam frame of the original: (t_Y, -t_Z, -t_X)
  TVector3 tangentVector = e3D.alphaEnd - e3D.vertex;
  TVector3 tangentVectorBEAM(tangentVector.Y(), -tangentVector.Z(), -tangentVector.X());
  out<<TMath::RadToDeg()*tangentVectorBEAM.Theta()<<std::endl
     <<TMath::RadToDeg()*tangentVectorBEAM.Phi()<<std::endl;
  out<<"alpha Len = "<<tangentVector.Mag()<<std::endl
     <<"carb Len = "<<(e3D.carbonEnd - e3D.vertex).Mag()<<std::endl;
}
////////////////////////////////////////////////////////////////////////////////
double ShuEventClock::update(double unixTimeSec){

  if(isFirst){
    lastTimestamp = unixTimeSec;
    isFirst = false;
  }
  double deltaTimeSec = unixTimeSec - lastTimestamp;
  lastTimestamp = unixTimeSec;
  return deltaTimeSec;
}
////////////////////////////////////////////////////////////////////////////////
ShuTreeWriter::ShuTreeWriter(const std::string & treeName, const std::string & fileName, int flushEvery):
  myFlushEvery(flushEvery>0 ? flushEvery : 200), filename(fileName.c_str()) {

  myTree = new TTree(treeName.c_str(), treeName.c_str());
  // branches of the original tree, in its order
  myTree->Branch("eventIndex", &eventIndex, "eventIndex/I");
  myTree->Branch("eventID", &eventID, "eventID/I");
  myTree->Branch("raw_max_charge", &raw_max_charge, "raw_max_charge/D");
  myTree->Branch("raw_total_charge", &raw_total_charge, "raw_total_charge/D");
  myTree->Branch("cluster_max_charge", &cluster_max_charge, "cluster_max_charge/D");
  myTree->Branch("cluster_total_charge", &cluster_total_charge, "cluster_total_charge/D");
  myTree->Branch("vCarbon", &vCarbon);
  myTree->Branch("vAlpha", &vAlpha);
  myTree->Branch("vVertex", &vVertex);
  myTree->Branch("chi2pdof1", &chi2pdof1, "chi2pdof1/D");
  myTree->Branch("chi2pdof2", &chi2pdof2, "chi2pdof2/D");
  myTree->Branch("chargeAlphaU", &chargeAlphaU, "chargeAlphaU/D");
  myTree->Branch("chargeAlphaV", &chargeAlphaV, "chargeAlphaV/D");
  myTree->Branch("chargeAlphaW", &chargeAlphaW, "chargeAlphaW/D");
  myTree->Branch("chargeCarbonU", &chargeCarbonU, "chargeCarbonU/D");
  myTree->Branch("chargeCarbonV", &chargeCarbonV, "chargeCarbonV/D");
  myTree->Branch("chargeCarbonW", &chargeCarbonW, "chargeCarbonW/D");
  myTree->Branch("deltaTimeSec", &deltaTimeSec, "deltaTimeSec/D");
  myTree->Branch("totalNumberLitPixelsU", &totalNumberLitPixelsU, "totalNumberLitPixelsU/D");
  myTree->Branch("totalNumberLitPixelsV", &totalNumberLitPixelsV, "totalNumberLitPixelsV/D");
  myTree->Branch("totalNumberLitPixelsW", &totalNumberLitPixelsW, "totalNumberLitPixelsW/D");
  myTree->Branch("pointsU_Save", &pointsU_Save);
  myTree->Branch("pointsV_Save", &pointsV_Save);
  myTree->Branch("pointsW_Save", &pointsW_Save);
  myTree->Branch("cart_UV_Save", &cart_UV_Save);
  myTree->Branch("cart_UW_Save", &cart_UW_Save);
  myTree->Branch("skipped", &skipped, "skipped/O");
  myTree->Branch("chi2pdofU", &chi2pdofU, "chi2pdofU/D");
  myTree->Branch("chi2pdofV", &chi2pdofV, "chi2pdofV/D");
  myTree->Branch("chi2pdofW", &chi2pdofW, "chi2pdofW/D");
  myTree->Branch("selected", &selected);
  myTree->Branch("filename", &filename);
  myTree->Branch("trackFoundU", &trackFoundU, "trackFoundU/O");
  myTree->Branch("trackFoundV", &trackFoundV, "trackFoundV/O");
  myTree->Branch("trackFoundW", &trackFoundW, "trackFoundW/O");
  myTree->Branch("runId_saved", &runId_saved, "runId_saved/L");
  myTree->Branch("isFlipped", &isFlipped, "isFlipped/O");
  // new branches (version 2)
  myTree->Branch("cart_VW_Save", &cart_VW_Save);
  myTree->Branch("beamtrigger_65_5", &beamtrigger_65_5, "beamtrigger_65_5/O");
  myTree->Branch("rawInput_max_charge", &rawInput_max_charge, "rawInput_max_charge/D");
  myTree->Branch("rawInput_total_charge", &rawInput_total_charge, "rawInput_total_charge/D");
  myTree->Branch("distanceUV", &distanceUV, "distanceUV/D");
  myTree->Branch("distanceUW", &distanceUW, "distanceUW/D");
  myTree->Branch("distanceVW", &distanceVW, "distanceVW/D");
  myTree->Branch("fitStatusU", &fitStatusU, "fitStatusU/I");
  myTree->Branch("fitStatusV", &fitStatusV, "fitStatusV/I");
  myTree->Branch("fitStatusW", &fitStatusW, "fitStatusW/I");
  // hybrid algorithm
  myTree->Branch("vertexSource", &vertexSource, "vertexSource/I");
  myTree->Branch("tpcrecoVertex", &tpcrecoVertex);
}
////////////////////////////////////////////////////////////////////////////////
void ShuTreeWriter::fill(const ShuEventResult & aResult, long entry, double eventDeltaTimeSec){

  // INIT: values of the original for every event. As in the original, cart_UV_Save, cart_UW_Save
  // and selected are NOT reset: a skipped event keeps the values of the previous event.
  trackFoundU = trackFoundV = trackFoundW = true;
  chi2pdofU = chi2pdofV = chi2pdofW = -999.9;
  eventIndex = -1;
  eventID = -1;
  raw_max_charge = raw_total_charge = cluster_max_charge = cluster_total_charge = -12345.6;
  chargeAlphaU = chargeAlphaV = chargeAlphaW = -12345.6;
  chargeCarbonU = chargeCarbonV = chargeCarbonW = -12345.6;
  chi2pdof1 = chi2pdof2 = -12345.6;
  deltaTimeSec = -12345.6;
  totalNumberLitPixelsU = totalNumberLitPixelsV = totalNumberLitPixelsW = -12345.6;
  vCarbon.SetXYZ(0, 0, 0);
  vAlpha.SetXYZ(0, 0, 0);
  vVertex.SetXYZ(0, 0, 0);
  pointsU_Save = pointsV_Save = pointsW_Save = emptyPointsTuple();
  skipped = false;
  isFlipped = false;
  runId_saved = aResult.runId;
  // new branches: reset for every event
  cart_VW_Save = Cartesian3D().asTuple();
  beamtrigger_65_5 = false;
  rawInput_max_charge = aResult.rawInput_max_charge;
  rawInput_total_charge = aResult.rawInput_total_charge;
  distanceUV = distanceUW = distanceVW = -12345.6;
  fitStatusU = fitStatusV = fitStatusW = 0;
  vertexSource = aResult.vertexSource;
  tpcrecoVertex = aResult.tpcrecoVertex;

  if(aResult.skipped || !aResult.processed){
    skipped = true;
    myTree->Fill();
    ++nFilled;
    return;
  }

  const Event3D & e3D = aResult.event3D;
  const auto & planes = aResult.planes;
  chi2pdofU = planes[definitions::projection_type::DIR_U].chi2pdof;
  chi2pdofV = planes[definitions::projection_type::DIR_V].chi2pdof;
  chi2pdofW = planes[definitions::projection_type::DIR_W].chi2pdof;
  trackFoundU = planes[definitions::projection_type::DIR_U].trackFound;
  trackFoundV = planes[definitions::projection_type::DIR_V].trackFound;
  trackFoundW = planes[definitions::projection_type::DIR_W].trackFound;
  cart_UV_Save = e3D.cartesian[PAIR_UV].asTuple();
  cart_UW_Save = e3D.cartesian[PAIR_UW].asTuple();
  cart_VW_Save = e3D.cartesian[PAIR_VW].asTuple();
  chi2pdof1 = e3D.chi2pdof1;
  chi2pdof2 = e3D.chi2pdof2;
  vVertex = e3D.vertex;
  selected = planePairName(e3D.selectedPair);
  eventIndex = entry;
  eventID = aResult.eventId;
  raw_max_charge = aResult.raw_max_charge;
  raw_total_charge = aResult.raw_total_charge;
  cluster_max_charge = aResult.cluster_max_charge;
  cluster_total_charge = aResult.cluster_total_charge;
  chargeCarbonU = aResult.chargeCarbon[definitions::projection_type::DIR_U];
  chargeAlphaU = aResult.chargeAlpha[definitions::projection_type::DIR_U];
  chargeCarbonV = aResult.chargeCarbon[definitions::projection_type::DIR_V];
  chargeAlphaV = aResult.chargeAlpha[definitions::projection_type::DIR_V];
  chargeAlphaW = aResult.chargeAlpha[definitions::projection_type::DIR_W];
  chargeCarbonW = aResult.chargeCarbon[definitions::projection_type::DIR_W];
  deltaTimeSec = eventDeltaTimeSec;
  totalNumberLitPixelsU = aResult.litPixels[definitions::projection_type::DIR_U];
  totalNumberLitPixelsV = aResult.litPixels[definitions::projection_type::DIR_V];
  totalNumberLitPixelsW = aResult.litPixels[definitions::projection_type::DIR_W];
  isFlipped = e3D.isFlipped;
  vCarbon = e3D.carbonEnd;
  vAlpha = e3D.alphaEnd;
  pointsU_Save = planes[definitions::projection_type::DIR_U].asTuple();
  pointsV_Save = planes[definitions::projection_type::DIR_V].asTuple();
  pointsW_Save = planes[definitions::projection_type::DIR_W].asTuple();
  beamtrigger_65_5 = aResult.beamTrigger;
  distanceUV = e3D.pairDistance[PAIR_UV];
  distanceUW = e3D.pairDistance[PAIR_UW];
  distanceVW = e3D.pairDistance[PAIR_VW];
  fitStatusU = planes[definitions::projection_type::DIR_U].fitStatus;
  fitStatusV = planes[definitions::projection_type::DIR_V].fitStatus;
  fitStatusW = planes[definitions::projection_type::DIR_W].fitStatus;

  myTree->Fill();
  // original: FlushBaskets() when the loop index is a multiple of 200
  if(entry % myFlushEvery == 0) myTree->FlushBaskets();
  ++nFilled;
}
////////////////////////////////////////////////////////////////////////////////
const std::array<const char *, ShuTrackTreeBranch::nLeaves> & ShuTrackTreeBranch::leafNames(){
  static const std::array<const char *, nLeaves> names{{
    "eventIndex", "skipped", "isFlipped", "selectedPair",
    "distanceUV", "distanceUW", "distanceVW",
    "chi2pdof1", "chi2pdof2", "chi2pdofU", "chi2pdofV", "chi2pdofW",
    "fitStatusU", "fitStatusV", "fitStatusW",
    "chargeAlphaU", "chargeAlphaV", "chargeAlphaW",
    "chargeCarbonU", "chargeCarbonV", "chargeCarbonW",
    "totalNumberLitPixelsU", "totalNumberLitPixelsV", "totalNumberLitPixelsW",
    "raw_max_charge", "raw_total_charge", "rawInput_max_charge", "rawInput_total_charge",
    "cluster_max_charge", "cluster_total_charge",
    "beamtrigger_65_5", "deltaTimeSec",
    "vertexSource", "tpcrecoVertexX", "tpcrecoVertexY", "tpcrecoVertexZ"}};
  return names;
}
////////////////////////////////////////////////////////////////////////////////
void ShuTrackTreeBranch::attach(TTree * aTree, const std::string & branchName){

  if(!aTree) return;
  std::string leafList;
  for(const auto & aName: leafNames()) leafList += (leafList.empty() ? "" : ":") + std::string(aName) + "/D";
  aTree->Branch(branchName.c_str(), myValues.data(), leafList.c_str());
}
////////////////////////////////////////////////////////////////////////////////
void ShuTrackTreeBranch::set(const ShuEventResult & aResult, long entry, double deltaTimeSec){

  const Event3D & e3D = aResult.event3D;
  const auto & planes = aResult.planes;
  int i = 0;
  myValues[i++] = entry;
  myValues[i++] = aResult.skipped;
  myValues[i++] = e3D.isFlipped;
  myValues[i++] = aResult.skipped ? -1 : e3D.selectedPair;
  for(int iPair=PAIR_UV; iPair<=PAIR_VW; ++iPair) myValues[i++] = e3D.pairDistance[iPair];
  myValues[i++] = e3D.chi2pdof1;
  myValues[i++] = e3D.chi2pdof2;
  for(int iDir=0; iDir<3; ++iDir) myValues[i++] = planes[iDir].chi2pdof;
  for(int iDir=0; iDir<3; ++iDir) myValues[i++] = planes[iDir].fitStatus;
  for(int iDir=0; iDir<3; ++iDir) myValues[i++] = aResult.chargeAlpha[iDir];
  for(int iDir=0; iDir<3; ++iDir) myValues[i++] = aResult.chargeCarbon[iDir];
  for(int iDir=0; iDir<3; ++iDir) myValues[i++] = aResult.litPixels[iDir];
  myValues[i++] = aResult.raw_max_charge;
  myValues[i++] = aResult.raw_total_charge;
  myValues[i++] = aResult.rawInput_max_charge;
  myValues[i++] = aResult.rawInput_total_charge;
  myValues[i++] = aResult.cluster_max_charge;
  myValues[i++] = aResult.cluster_total_charge;
  myValues[i++] = aResult.beamTrigger;
  myValues[i++] = deltaTimeSec;
  myValues[i++] = aResult.vertexSource;
  myValues[i++] = aResult.tpcrecoVertex.X();
  myValues[i++] = aResult.tpcrecoVertex.Y();
  myValues[i++] = aResult.tpcrecoVertex.Z();
}

} // namespace shu
