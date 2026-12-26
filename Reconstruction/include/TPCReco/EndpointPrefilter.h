#ifndef TPCRECO_RECONSTRUCTION_ENDPOINT_PREFILTER_H_
#define TPCRECO_RECONSTRUCTION_ENDPOINT_PREFILTER_H_
////////////////////////////////////////////////////////////////////////////////
// Vertex-free reconstruction (reconstruction.algorithm = prefilter).
//
//  1. denoising of shuAnalysis (threshold mean + 2.8 sigma, largest island; ShuDenoising.h),
//  2. the two most separated pixels of the clean cluster in U, V, W: endpoint 1 and endpoint 2,
//  3. the plane pair whose endpoint times agree best, both pairings of the ends tried,
//  4. 3D endpoints: strip crossing of this pair, Z = mean of the two times.
//
// No vertex, no line fit, no alpha / carbon assignment. The track has ONE segment of UNKNOWN PID from
// endpoint 1 to endpoint 2; the order of the ends has no physical meaning.
////////////////////////////////////////////////////////////////////////////////
#include <array>
#include <memory>
#include <ostream>
#include <vector>

#include <TH2D.h>
#include <TVector2.h>
#include <TVector3.h>

#include "TPCReco/ShuConfig.h"
#include "TPCReco/ShuDenoising.h"
#include "TPCReco/Track3D.h"

class EventTPC;
class GeometryTPC;

struct EndpointResult {
  bool processed{false};
  bool skipped{false};                              ///< no charge island in at least one plane
  shu::PlaneHistos clean;                           ///< clean clusters U, V, W (time [mm] x strip [mm])
  std::array<std::array<TVector2, 2>, 3> endpoints; ///< (time, strip) [mm] of the two ends in U, V, W
  std::array<double, 3> charge{{0, 0, 0}};          ///< charge of the clean clusters [ADC]
  std::array<int, 3> litPixels{{0, 0, 0}};
  double maxChargeTime{0};                          ///< maximum over time bins of the U+V+W clean charge [ADC]
  std::array<double, 3> pairDistance{{-1, -1, -1}}; ///< [mm] UV, UW, VW: distance of the endpoint times, better pairing
  int selectedPair{-1};                             ///< shu::PAIR_UV, PAIR_UW, PAIR_VW
  bool endsSwapped{false};                          ///< endpoint 1 of the first plane = endpoint 2 of the second one
  bool hasPosition{false};                          ///< the strips of the selected pair cross
  TVector3 end1, end2;                              ///< 3D endpoints [mm]
  double thirdPlaneResidual{-1};                    ///< [mm] 3D ends projected on the third plane vs its own ends
  /// charge-weighted sums over all pixels, dx = distance [mm] from the endpoint 1 - endpoint 2 line of the plane
  double sumDQdx{0}, sumDQdx2{0}, sumDQexpdx{0};    ///< dQ dx, dQ dx^2, dQ exp(dx / 1 mm)

  double getTotalCharge() const { return charge[0]+charge[1]+charge[2]; }
  double getLength() const { return (end2-end1).Mag(); }
  TVector3 getMiddle() const { return 0.5*(end1+end2); }
};

class EndpointPrefilter {
public:
  explicit EndpointPrefilter(const shu::DenoisingConfig & aConfig = shu::DenoisingConfig()) : myConfig(aConfig) {}

  void setGeometry(std::shared_ptr<GeometryTPC> aGeometryPtr) { myGeometryPtr = aGeometryPtr; }

  const EndpointResult & reconstruct(EventTPC & aEvent);
  const EndpointResult & getResult() const { return myResult; }

  /// one segment endpoint 1 -> endpoint 2 (UNKNOWN PID); empty when there are no 3D endpoints
  Track3D makeTrack3D(const std::vector<TH2D> & recHits) const;

  static void print(std::ostream & out, const EndpointResult & aResult);

private:
  void findPosition();

  shu::DenoisingConfig myConfig;
  std::shared_ptr<GeometryTPC> myGeometryPtr;
  EndpointResult myResult;
};
#endif
