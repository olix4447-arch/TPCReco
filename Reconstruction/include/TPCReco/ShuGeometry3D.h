#ifndef TPCRECO_RECONSTRUCTION_SHU_GEOMETRY3D_H_
#define TPCRECO_RECONSTRUCTION_SHU_GEOMETRY3D_H_
////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 3: 3D geometry
//
// Port of getCar2p(), get2pxyz(), calculateDistance() and of the choice of the
// plane pair and of the alpha/carbon orientation (mainloop of the original).
//
//  - every pair of planes (UV, UW, VW) gives 3D points: X,Y from the crossing of
//    the strips at the strip positions of the 2D points of the two planes
//    (GeometryTPC::GetUVWCrossPointInMM), Z = mean of the two times [mm];
//  - the pair whose (z_vertex, z_alpha, z_carbon) of the two planes are the
//    closest (Euclidean distance) is chosen (order UV, UW, VW; ties: first);
//  - if the carbon end is farther from the vertex than the alpha end, the two
//    are swapped (isFlipped).
////////////////////////////////////////////////////////////////////////////////
#include <array>
#include <string>
#include <tuple>

#include <TVector3.h>

#include "TPCReco/ShuConfig.h"
#include "TPCReco/ShuTrack2D.h"

class GeometryTPC;

namespace shu {

/// pairs of planes, in the order of the original
enum PlanePair { PAIR_UV = 0, PAIR_UW = 1, PAIR_VW = 2 };
const char * planePairName(int aPair);

/// 3D points of one pair of planes (the tuple "cart_UV_Save" ... of the original)
struct Cartesian3D {
  TVector3 vertex{-12345.6, -12345.6, -12345.6};
  TVector3 alphaEnd{-12345.6, -12345.6, -12345.6};
  TVector3 carbonEnd{-12345.6, -12345.6, -12345.6};
  TVector3 vertexFitDir{-12345.6, -12345.6, -12345.6};  ///< from the direction points of the 2D line fits
  TVector3 alphaFitDir{-12345.6, -12345.6, -12345.6};

  using Tuple = std::tuple<TVector3, TVector3, TVector3, TVector3, TVector3>;
  Tuple asTuple() const { return std::make_tuple(vertex, alphaEnd, carbonEnd, vertexFitDir, alphaFitDir); }
};

/// 3D result of the event
struct Event3D {
  std::array<Cartesian3D, 3> cartesian;     ///< [PAIR_UV, PAIR_UW, PAIR_VW]
  std::array<double, 3> pairDistance{{0, 0, 0}}; ///< distance of the (z_V, z_A, z_C) of the two planes of each pair
  int selectedPair{PAIR_UV};
  double chi2pdof1{-12345.6};               ///< chi2/ndf of the 2D fits of the two planes of the chosen pair
  double chi2pdof2{-12345.6};
  TVector3 vertex, alphaEnd, carbonEnd;     ///< vVertex, vAlpha, vCarbon of the original
  bool isFlipped{false};
};

/// 3D points from two planes; dirOne/dirTwo = definitions::projection_type::DIR_U/V/W
Cartesian3D getCar2p(const PlanePoints & one, const PlanePoints & two, const GeometryTPC & geometry,
                     int dirOne, int dirTwo);

/// sqrt(dx^2+dy^2+dz^2) (calculateDistance)
double calculateDistance(double x1, double y1, double z1, double x2, double y2, double z2);

/// hybrid: replace the 3D vertex of the event and redo the alpha/carbon orientation with it
/// (ends of the selected pair as built, before any swap)
void replaceVertex(Event3D & aEvent3D, const TVector3 & aVertex, const Geometry3DConfig & aConfig);

/// all three pairs, choice of the pair, orientation (planes: [U, V, W])
Event3D build3D(const std::array<PlanePoints, 3> & planes, const GeometryTPC & geometry, const Geometry3DConfig & aConfig);

} // namespace shu
#endif // TPCRECO_RECONSTRUCTION_SHU_GEOMETRY3D_H_
