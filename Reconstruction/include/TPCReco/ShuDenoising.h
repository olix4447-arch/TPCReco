#ifndef TPCRECO_RECONSTRUCTION_SHU_DENOISING_H_
#define TPCRECO_RECONSTRUCTION_SHU_DENOISING_H_
////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 1: denoising and 2D clustering
//
// Port of applyThreshold(), removeSmallIslands(), findIsland(), applyMask(),
// processHistograms() and of the charge / pixel counting functions of the
// original shuAnalysis program. The arithmetic and the order of all operations
// on the histograms are the same as in the original; only the constants come
// from DenoisingConfig and the histograms are passed by reference.
//
// Input: strip-vs-time projections of the event (EventTPC::get2DProjection with
// DIR_TIME_U/V/W, filter_type::none, scale_type::mm): X = time [mm], Y = strip [mm].
////////////////////////////////////////////////////////////////////////////////
#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <TH1.h>
#include <TH2D.h>

#include "TPCReco/ShuConfig.h"

namespace shu {

/// U, V, W histograms (index = definitions::projection_type::DIR_U, DIR_V, DIR_W)
using PlaneHistos = std::array<std::shared_ptr<TH2D>, 3>;

/// Histograms made inside this scope are not attached to the current ROOT directory
/// (the shuAnalysis temporaries must not end up e.g. in the tpcReco output file).
/// Does not change any numerical result.
class NoAddDirectoryScope {
public:
  NoAddDirectoryScope() : myStatus(TH1::AddDirectoryStatus()) { TH1::AddDirectory(false); }
  ~NoAddDirectoryScope() { TH1::AddDirectory(myStatus); }
  NoAddDirectoryScope(const NoAddDirectoryScope &) = delete;
  NoAddDirectoryScope & operator=(const NoAddDirectoryScope &) = delete;
private:
  bool myStatus;
};

/// Unique name for a temporary projection (TH2::ProjectionX/Y). With the default name "<histo>_px"
/// TH2::ProjectionX() REUSES any object of that name already known to ROOT (gROOT->FindObject), e.g.
/// the TrackBuilder member hTimeProjection, a copy of the projection of the same event histogram made
/// in TrackBuilder::setEvent(): deleting the returned "temporary" then frees an object owned elsewhere
/// ("free(): invalid size" in tpcWebGUI). A unique name always gives a new, private histogram.
std::string uniqueProjectionName(const char * tag);

/// applyThreshold(): mean and sample standard deviation of ALL bins with time bin >= firstTimeBin
/// (signal included), threshold = mean + nSigma*sigma; bins below the threshold (all time bins)
/// are set to 0. In place.
void applyThreshold(TH2D & hist, const DenoisingConfig & aConfig);

/// findIsland(): bins with content > threshold reachable from (x,y) through the 4 neighbours, with the
/// neighbour conditions of the original recursive code (x>0, y>0, x<NbinsX-1, y<NbinsY-1). Visited bins
/// are set to -1. The original recursion is replaced by an explicit stack: the set of bins is the same
/// (it does not depend on the order of the visits), but there is no stack overflow for large islands.
void findIsland(TH2D & hist, int x, int y, double threshold, std::vector<std::pair<int,int> > & island);

/// removeSmallIslands(): islands of bins > fraction*maximum; all islands are marked with -1, then all
/// bins except the largest island are set to 0, so the largest island remains marked with -1 (mask).
/// Returns 0, or -100 when there is no island (histogram not cleared then, as in the original).
int removeSmallIslands(TH2D & hist, double fraction);

/// applyMask(): bins of hist where mask!=-1 are set to 0.
void applyMask(TH2D & hist, const TH2D & mask);

/// Result of processHistograms()
struct DenoisingResult {
  PlaneHistos clean;  ///< thresholded histograms restricted to the largest island (UHist2DClean2 ... of the original)
  int status{0};      ///< 0, or -100 if at least one plane has no island (event "skipped" in the original)
};

/// processHistograms(): for each plane applyThreshold(), copy, removeSmallIslands() on the original
/// and applyMask() on the copy. ATTENTION (as in the original): the input histograms are modified -
/// on return they hold the island masks (-1 in the largest island, 0 elsewhere).
DenoisingResult processHistograms(PlaneHistos & histos, const DenoisingConfig & aConfig);

/// sum of all bin contents (getTotalCharge)
double getTotalCharge(const TH2D & hist);
/// sum over U, V and W (getTotalCharge_UVW)
double getTotalCharge_UVW(const PlaneHistos & histos);
/// maximum over time bins of the U+V+W charge per time bin (getMaxCharge_time)
double getMaxCharge_time(const PlaneHistos & histos);
/// number of bins with content > 0 (CountNonZeroPixels)
int countNonZeroPixels(const TH2D & hist);
/// any non-zero bin with strip position in [yCenter-yWidth, yCenter+yWidth] (HasTriggerInYRange;
/// non-const because TAxis::FindBin() of the original is non-const)
bool hasTriggerInYRange(TH2D & hist, double yCenter, double yWidth);

} // namespace shu
#endif // TPCRECO_RECONSTRUCTION_SHU_DENOISING_H_
