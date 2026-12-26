#include <algorithm>
#include <cmath>
#include <iomanip>

#include "TPCReco/EndpointPrefilter.h"
#include "TPCReco/EventTPC.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/ShuGeometry3D.h"
#include "TPCReco/ShuTrack2D.h"
#include "TPCReco/colorText.h"
/////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////
const EndpointResult & EndpointPrefilter::reconstruct(EventTPC & aEvent){

  myResult = EndpointResult();
  myResult.processed = true;

  shu::NoAddDirectoryScope noDirectory;
  const std::array<definitions::projection_type, 3> projections{{definitions::projection_type::DIR_TIME_U,
                                                                 definitions::projection_type::DIR_TIME_V,
                                                                 definitions::projection_type::DIR_TIME_W}};
  shu::PlaneHistos histos; // copies: processHistograms() overwrites its input
  for(int iDir=0;iDir<3;++iDir){
    auto aHisto = aEvent.get2DProjection(projections[iDir], filter_type::none, scale_type::mm);
    histos[iDir].reset(static_cast<TH2D*>(aHisto->Clone()));
  }
  auto denoised = shu::processHistograms(histos, myConfig);
  myResult.clean = denoised.clean;
  myResult.skipped = denoised.status!=0;
  if(myResult.skipped) return myResult;

  myResult.maxChargeTime = shu::getMaxCharge_time(myResult.clean);
  for(int iDir=0;iDir<3;++iDir){
    const TH2D & aCluster = *myResult.clean[iDir];
    myResult.charge[iDir] = shu::getTotalCharge(aCluster);
    myResult.litPixels[iDir] = shu::countNonZeroPixels(aCluster);
    const auto ends = shu::findMostSeparatedPixels(aCluster);
    myResult.endpoints[iDir] = {{ends.first, ends.second}};

    const TVector2 direction = ends.second - ends.first;
    const double norm = direction.Mod();
    for(int iX=1;iX<=aCluster.GetNbinsX();++iX){
      for(int iY=1;iY<=aCluster.GetNbinsY();++iY){
        const double dQ = aCluster.GetBinContent(iX, iY);
        if(!(dQ>0)) continue;
        const TVector2 aPixel(aCluster.GetXaxis()->GetBinCenter(iX), aCluster.GetYaxis()->GetBinCenter(iY));
        const double dx = norm>0 ? std::abs(direction ^ (aPixel - ends.first))/norm : 0.0;
        myResult.sumDQdx += dQ*dx;
        myResult.sumDQdx2 += dQ*dx*dx;
        myResult.sumDQexpdx += dQ*std::exp(dx);
      }
    }
  }
  findPosition();
  return myResult;
}
/////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////
void EndpointPrefilter::findPosition(){

  constexpr int planes[3][2] = {{0, 1}, {0, 2}, {1, 2}}; // UV, UW, VW
  std::array<bool, 3> swapped{{false, false, false}};
  int best = 0;
  for(int iPair=0;iPair<3;++iPair){
    const auto & a = myResult.endpoints[planes[iPair][0]];
    const auto & b = myResult.endpoints[planes[iPair][1]];
    const double direct = std::hypot(a[0].X()-b[0].X(), a[1].X()-b[1].X());
    const double crossed = std::hypot(a[0].X()-b[1].X(), a[1].X()-b[0].X());
    swapped[iPair] = crossed<direct;
    myResult.pairDistance[iPair] = std::min(direct, crossed);
    if(myResult.pairDistance[iPair]<myResult.pairDistance[best]) best = iPair;
  }
  myResult.selectedPair = best;
  myResult.endsSwapped = swapped[best];
  if(!myGeometryPtr) return;

  const int planeA = planes[best][0], planeB = planes[best][1], planeC = 3-planeA-planeB;
  std::array<TVector3, 2> ends;
  std::array<TVector2, 2> predicted; // on the third plane
  for(int iEnd=0;iEnd<2;++iEnd){
    const TVector2 & a = myResult.endpoints[planeA][iEnd];
    const TVector2 & b = myResult.endpoints[planeB][myResult.endsSwapped ? 1-iEnd : iEnd];
    TVector2 xy;
    if(!myGeometryPtr->GetUVWCrossPointInMM(planeA, a.Y(), planeB, b.Y(), xy)) return;
    ends[iEnd].SetXYZ(xy.X(), xy.Y(), 0.5*(a.X()+b.X()));
    bool isError = false;
    predicted[iEnd].Set(ends[iEnd].Z(), myGeometryPtr->Cartesian2posUVW(xy, planeC, isError));
  }
  myResult.end1 = ends[0];
  myResult.end2 = ends[1];
  myResult.hasPosition = true;
  const auto & c = myResult.endpoints[planeC];
  myResult.thirdPlaneResidual = 0.5*std::min((predicted[0]-c[0]).Mod() + (predicted[1]-c[1]).Mod(),
                                             (predicted[0]-c[1]).Mod() + (predicted[1]-c[0]).Mod());
}
/////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////
Track3D EndpointPrefilter::makeTrack3D(const std::vector<TH2D> & recHits) const {

  Track3D aTrack;
  if(!myResult.hasPosition || !(myResult.getLength()>0)) return aTrack;
  TrackSegment3D aSegment;
  aSegment.setGeometry(myGeometryPtr);
  aSegment.setStartEnd(myResult.end1, myResult.end2);
  aSegment.setRecHits(recHits);
  aSegment.setPID(pid_type::UNKNOWN);
  aTrack.addSegment(aSegment);
  return aTrack;
}
/////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////
void EndpointPrefilter::print(std::ostream & out, const EndpointResult & aResult){

  if(aResult.skipped){
    out<<KRED<<"prefilter: no charge island in at least one plane, event skipped"<<RST<<std::endl;
    return;
  }
  const auto flags = out.flags();
  const auto precision = out.precision();
  out<<std::fixed<<std::setprecision(1);
  auto point = [&out](const TVector3 & p){ out<<"("<<p.X()<<", "<<p.Y()<<", "<<p.Z()<<")"<<std::endl; };
  out<<KBLU<<"prefilter (no vertex): "<<RST<<"plane pair "<<shu::planePairName(aResult.selectedPair)
     <<(aResult.endsSwapped ? ", ends swapped" : "")<<std::endl;
  if(aResult.hasPosition){
    out<<KBLU<<"Endpoint 1 [mm]: "<<RST; point(aResult.end1);
    out<<KBLU<<"Endpoint 2 [mm]: "<<RST; point(aResult.end2);
    out<<KBLU<<"Middle [mm]: "<<RST; point(aResult.getMiddle());
    out<<KBLU<<"Endpoint distance 3D [mm]: "<<RST<<aResult.getLength()<<std::endl;
    out<<KBLU<<"Third plane residual [mm]: "<<RST<<aResult.thirdPlaneResidual<<std::endl;
  }
  out<<KBLU<<"Endpoint time distance UV, UW, VW [mm]: "<<RST<<aResult.pairDistance[0]<<", "<<aResult.pairDistance[1]<<", "
     <<aResult.pairDistance[2]<<std::endl;
  const double charge = aResult.getTotalCharge();
  out<<std::setprecision(0)<<KBLU<<"Cluster charge U, V, W, sum [ADC]: "<<RST<<aResult.charge[0]<<", "<<aResult.charge[1]<<", "
     <<aResult.charge[2]<<", "<<charge<<std::endl;
  out<<KBLU<<"Lit pixels U, V, W: "<<RST<<aResult.litPixels[0]<<", "<<aResult.litPixels[1]<<", "<<aResult.litPixels[2]<<std::endl;
  if(charge>0){
    out<<std::setprecision(2)<<KBLU<<"Sum dQ dx / Q [mm]: "<<RST<<aResult.sumDQdx/charge<<std::endl
       <<KBLU<<"Sum dQ dx^2 / Q [mm^2]: "<<RST<<aResult.sumDQdx2/charge<<std::endl
       <<KBLU<<"Sum dQ exp(dx/1mm) / Q: "<<RST<<aResult.sumDQexpdx/charge<<std::endl;
  }
  out.flags(flags);
  out.precision(precision);
}
/////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////
