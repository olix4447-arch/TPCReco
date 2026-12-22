#ifndef TPCRECO_RECONSTRUCTION_SHU_TRACK2D_H_
#define TPCRECO_RECONSTRUCTION_SHU_TRACK2D_H_
////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 2: 2D reconstruction in one U/V/W plane
//
// Port of FindMostSeparatedPixels(), definePoints(), findMinima(),
// findLineEndpoints(), closestVector(), fitAlphaEnd4(), findHistProperties(),
// findImprovedMinima4() and chargeDistribution() of the original program.
//
// Coordinates: X = time [mm] (drift direction), Y = strip position [mm].
// Algorithm of one plane (input: cleaned cluster of MODULE 1):
//  1. the two most separated non-zero pixels = the track ends,
//  2. maximum bin; the end farther from it = "far" end (alpha end candidate),
//     the nearer one = "near" end (carbon end),
//  3. charge along the line far end -> maximum (extended 1.5x, 45 bins, smoothed):
//     largest gradient in its second half = "minima" (vertex candidate),
//  4. straight line fit of the pixels on the alpha side of the vertex candidate;
//     the end points of the pixels along the fitted line closest to the
//     candidates = vertex and alpha end; two points of the fitted line at
//     x=-10 mm and x=44 mm give its direction (vertex -> alpha),
//  5. vertex, alpha end, near end and maximum are dithered by +- half a bin.
////////////////////////////////////////////////////////////////////////////////
#include <tuple>
#include <utility>
#include <vector>

#include <TH2D.h>
#include <TVector2.h>
#include <TRandom3.h>

#include "TPCReco/ShuConfig.h"

namespace shu {

/// 2D result of one plane (the 6 points of "pointsU/V/W" of the original, plus fit information)
struct PlanePoints {
  TVector2 vertex;         ///< vertex (time, strip) [mm]                       - tuple element 0
  TVector2 alphaEnd;       ///< alpha end                                       - tuple element 1
  TVector2 carbonEnd;      ///< carbon end (= "near endpoint")                  - tuple element 2
  TVector2 maxima;         ///< maximum charge bin                              - tuple element 3
  TVector2 vertexFitDir;   ///< point of the fitted line at x=fitDirectionX1/X2 on the vertex side - element 4
  TVector2 alphaFitDir;    ///< point of the fitted line on the alpha side                         - element 5
  double chi2pdof{-999.9}; ///< chi2/ndf of the line fit (-999.9: fit not done or failed, as in the original)
  bool trackFound{true};   ///< trackFoundU/V/W of the original (never changed there)
  int fitStatus{0};        ///< 0: fit done, -1: TFitResultPtr==-1 (all points = failedFitValue before dithering)
  bool vertexSeeded{false};///< hybrid: the 2D fit started from an external (TPCReco) vertex, not from findMinima()

  using Tuple = std::tuple<TVector2, TVector2, TVector2, TVector2, TVector2, TVector2>;
  /// the tuple stored in the original output tree (pointsU_Save, ...)
  Tuple asTuple() const { return std::make_tuple(vertex, alphaEnd, carbonEnd, maxima, vertexFitDir, alphaFitDir); }
};

/// two most separated non-zero pixels (bin centres); (0,0),(0,0) if there are less than 2
std::pair<TVector2, TVector2> findMostSeparatedPixels(const TH2D & hist);

/// far end, near end and maximum bin: the end farther from the maximum is the far end
std::tuple<TVector2, TVector2, TVector2> definePoints(const TH2D & hist, TVector2 end1, TVector2 end2);

/// vertex candidate from the charge distribution along farEndpoint -> maxima
TVector2 findMinima(const TH2D & hist, TVector2 farEndpoint, TVector2 maxima, const Track2DConfig & aConfig);

/// first and last non-empty bin (bin centres) along the line y = slope*x + intercept through the maximum bin
std::pair<TVector2, TVector2> findLineEndpoints(TH2D & hist, double slope, double intercept, double step);

/// first if it is closer to alphaEnd than second (float precision, as in the original)
TVector2 closestVector(const TVector2 & alphaEnd, const TVector2 & first, const TVector2 & second);

/// line fit of the alpha side; returns (vertex, alphaEnd, vertex-side direction point, alpha-side direction point);
/// chi2PerNdf is set only if the fit was done; fitStatus = -1 when the fit failed
std::tuple<TVector2, TVector2, TVector2, TVector2> fitAlphaEnd4(const TH2D & hist, TVector2 alphaEnd, TVector2 vertex,
                                                                 double & chi2PerNdf, int & fitStatus,
                                                                 const Track2DConfig & aConfig);

/// width of the time bins [mm] (difference of the first two bin centres)
double findHistProperties(const TH2D & hist);

/// the full 2D reconstruction of one plane (findImprovedMinima4 of the original); rand2 = generator of the dithering.
/// vertexSeed (hybrid algorithm): if given, it replaces the vertex candidate of findMinima()
PlanePoints findImprovedMinima4(const TH2D & hist, TRandom3 & rand2, const Track2DConfig & aConfig,
                                const TVector2 * vertexSeed = nullptr);

/// charge on the carbon side (element 0) and on the alpha side (element 1) of the vertex, along alpha->carbon
std::vector<double> chargeDistribution(const TH2D & hist, const PlanePoints & points);

} // namespace shu
#endif // TPCRECO_RECONSTRUCTION_SHU_TRACK2D_H_
