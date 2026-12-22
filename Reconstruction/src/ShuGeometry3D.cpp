////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 3: 3D geometry (see ShuGeometry3D.h)
////////////////////////////////////////////////////////////////////////////////
#include <cmath>

#include <TVector2.h>

#include "TPCReco/ShuGeometry3D.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/CommonDefinitions.h"

namespace shu {

////////////////////////////////////////////////////////////////////////////////
const char * planePairName(int aPair){
  switch(aPair){
  case PAIR_UV: return "UV";
  case PAIR_UW: return "UW";
  case PAIR_VW: return "VW";
  default: return "";
  }
}
////////////////////////////////////////////////////////////////////////////////
Cartesian3D getCar2p(const PlanePoints & one, const PlanePoints & two, const GeometryTPC & geometry,
                     int dirOne, int dirTwo){

  // value of the cross point when GetUVWCrossPointInMM() fails (parallel strips), as in the original
  const TVector2 noCrossPoint(-10000, -1000);
  Cartesian3D aResult;

  // vertex, alpha end, carbon end: X,Y from the strip positions (Y of the 2D points),
  // Z = mean of the two times (X of the 2D points)
  TVector2 XYinMM_pV(noCrossPoint), XYinMM_pA(noCrossPoint), XYinMM_pC(noCrossPoint);
  geometry.GetUVWCrossPointInMM(dirOne, one.vertex.Y(), dirTwo, two.vertex.Y(), XYinMM_pV);
  geometry.GetUVWCrossPointInMM(dirOne, one.alphaEnd.Y(), dirTwo, two.alphaEnd.Y(), XYinMM_pA);
  geometry.GetUVWCrossPointInMM(dirOne, one.carbonEnd.Y(), dirTwo, two.carbonEnd.Y(), XYinMM_pC);
  aResult.vertex    = TVector3(XYinMM_pV.X(), XYinMM_pV.Y(), (one.vertex.X() + two.vertex.X() )/2.0);
  aResult.alphaEnd  = TVector3(XYinMM_pA.X(), XYinMM_pA.Y(), (one.alphaEnd.X() + two.alphaEnd.X() )/2.0);
  aResult.carbonEnd = TVector3(XYinMM_pC.X(), XYinMM_pC.Y(), (one.carbonEnd.X() + two.carbonEnd.X() )/2.0);

  // the two direction points of the 2D line fits
  TVector2 XYinMM_pV_dir(noCrossPoint), XYinMM_pA_dir(noCrossPoint);
  geometry.GetUVWCrossPointInMM(dirOne, one.vertexFitDir.Y(), dirTwo, two.vertexFitDir.Y(), XYinMM_pV_dir);
  geometry.GetUVWCrossPointInMM(dirOne, one.alphaFitDir.Y(), dirTwo, two.alphaFitDir.Y(), XYinMM_pA_dir);
  aResult.vertexFitDir = TVector3(XYinMM_pV_dir.X(), XYinMM_pV_dir.Y(), (one.vertexFitDir.X() + two.vertexFitDir.X() )/2.0);
  aResult.alphaFitDir  = TVector3(XYinMM_pA_dir.X(), XYinMM_pA_dir.Y(), (one.alphaFitDir.X() + two.alphaFitDir.X() )/2.0);
  return aResult;
}
////////////////////////////////////////////////////////////////////////////////
double calculateDistance(double x1, double y1, double z1, double x2, double y2, double z2){
  return std::sqrt(std::pow(x2 - x1, 2) + std::pow(y2 - y1, 2) + std::pow(z2 - z1, 2));
}
////////////////////////////////////////////////////////////////////////////////
void replaceVertex(Event3D & aEvent3D, const TVector3 & aVertex, const Geometry3DConfig & aConfig){

  const Cartesian3D & selected = aEvent3D.cartesian[aEvent3D.selectedPair];
  aEvent3D.vertex = aVertex;
  const double mag_alpha  = (selected.alphaEnd-aVertex).Mag();
  const double mag_carbon = (selected.carbonEnd-aVertex).Mag();
  aEvent3D.isFlipped = aConfig.swapIfCarbonLonger && (mag_carbon > mag_alpha);
  aEvent3D.alphaEnd  = aEvent3D.isFlipped ? selected.carbonEnd : selected.alphaEnd;
  aEvent3D.carbonEnd = aEvent3D.isFlipped ? selected.alphaEnd : selected.carbonEnd;
}
////////////////////////////////////////////////////////////////////////////////
Event3D build3D(const std::array<PlanePoints, 3> & planes, const GeometryTPC & geometry, const Geometry3DConfig & aConfig){

  using definitions::projection_type;
  const PlanePoints & pU = planes[projection_type::DIR_U];
  const PlanePoints & pV = planes[projection_type::DIR_V];
  const PlanePoints & pW = planes[projection_type::DIR_W];
  Event3D aResult;

  // closeness of the two planes of a pair: times (X) of vertex, alpha end and carbon end
  aResult.pairDistance[PAIR_UV] = calculateDistance(pU.vertex.X(), pU.alphaEnd.X(), pU.carbonEnd.X(),
                                                    pV.vertex.X(), pV.alphaEnd.X(), pV.carbonEnd.X());
  aResult.pairDistance[PAIR_UW] = calculateDistance(pU.vertex.X(), pU.alphaEnd.X(), pU.carbonEnd.X(),
                                                    pW.vertex.X(), pW.alphaEnd.X(), pW.carbonEnd.X());
  aResult.pairDistance[PAIR_VW] = calculateDistance(pV.vertex.X(), pV.alphaEnd.X(), pV.carbonEnd.X(),
                                                    pW.vertex.X(), pW.alphaEnd.X(), pW.carbonEnd.X());

  aResult.cartesian[PAIR_UV] = getCar2p(pU, pV, geometry, projection_type::DIR_U, projection_type::DIR_V);
  aResult.cartesian[PAIR_UW] = getCar2p(pU, pW, geometry, projection_type::DIR_U, projection_type::DIR_W);
  aResult.cartesian[PAIR_VW] = getCar2p(pV, pW, geometry, projection_type::DIR_V, projection_type::DIR_W);

  // the closest pair; UV unless UW / VW is strictly closer (order and strict comparisons of the original)
  double minDistance = aResult.pairDistance[PAIR_UV];
  aResult.selectedPair = PAIR_UV;
  aResult.chi2pdof1 = pU.chi2pdof;
  aResult.chi2pdof2 = pV.chi2pdof;
  if(aResult.pairDistance[PAIR_UW] < minDistance){
    minDistance = aResult.pairDistance[PAIR_UW];
    aResult.selectedPair = PAIR_UW;
    aResult.chi2pdof1 = pU.chi2pdof;
    aResult.chi2pdof2 = pW.chi2pdof;
  }
  if(aResult.pairDistance[PAIR_VW] < minDistance){
    minDistance = aResult.pairDistance[PAIR_VW];
    aResult.selectedPair = PAIR_VW;
    aResult.chi2pdof1 = pV.chi2pdof;
    aResult.chi2pdof2 = pW.chi2pdof;
  }
  const Cartesian3D & selected = aResult.cartesian[aResult.selectedPair];
  aResult.vertex = selected.vertex;
  const TVector3 temp_alpha = selected.alphaEnd;
  const TVector3 temp_carbon = selected.carbonEnd;

  // orientation: the alpha end is the farther one
  double mag_alpha  = (temp_alpha-aResult.vertex).Mag();
  double mag_carbon = (temp_carbon-aResult.vertex).Mag();
  aResult.isFlipped = aConfig.swapIfCarbonLonger && (mag_carbon > mag_alpha);
  if(aResult.isFlipped){
    aResult.carbonEnd = temp_alpha;
    aResult.alphaEnd  = temp_carbon;
  }
  else {
    aResult.carbonEnd = temp_carbon;
    aResult.alphaEnd  = temp_alpha;
  }
  return aResult;
}

} // namespace shu
