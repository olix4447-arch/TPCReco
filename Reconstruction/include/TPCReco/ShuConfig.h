#ifndef TPCRECO_RECONSTRUCTION_SHU_CONFIG_H_
#define TPCRECO_RECONSTRUCTION_SHU_CONFIG_H_
////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 5: configuration
//
// All numerical constants of the original shuAnalysis program in one place.
// The default values are EXACTLY the constants of the original code, so a
// configuration without any key reproduces the original algorithm.
//
// The values can be changed in a JSON file given to the TrackBuilder with
//   --reconstruction.algorithm shu --reconstruction.shuConfigFile <file.json>
// (example with all keys: resources/shuAnalysis_config.json). Keys starting
// with "_" are comments and are ignored; unknown keys give a warning.
////////////////////////////////////////////////////////////////////////////////
#include <string>
#include <ostream>
#include <boost/property_tree/ptree.hpp>

namespace shu {

/// MODULE 1: denoising and 2D clustering (applyThreshold, removeSmallIslands)
struct DenoisingConfig {
  double thresholdNSigma{2.8};       ///< threshold = mean + thresholdNSigma * sigma (sample standard deviation)
  int thresholdStatsFirstTimeBin{11};///< mean and sigma are computed from the time bins >= this one (1 = first bin)
  double islandFraction{0.08};       ///< island bins: content > islandFraction * (maximum bin of the thresholded histogram)
};

/// MODULE 2: 2D reconstruction in each U/V/W plane
struct Track2DConfig {
  // findMinima(): charge distribution along the line farEndpoint -> maximum
  int minimaNBins{45};                    ///< number of bins of the distribution
  double minimaLineExtension{1.5};        ///< line length = minimaLineExtension * |maximum - farEndpoint|
  double minimaGradientStartOffset{2.0};  ///< [mm] gradient search starts at lineLength/2 + offset
  int minimaSmoothTimes{1};               ///< TH1::Smooth(n) of the distribution (original: Smooth() = 1 time, 0 = none)
  /// initial value of the maximal gradient: "min"    = std::numeric_limits<double>::min()  (ORIGINAL code:
  ///                                                    smallest POSITIVE double, only rising gradients accepted)
  ///                                        "lowest" = std::numeric_limits<double>::lowest() (the intention of
  ///                                                    the hand-cleaned file, "lowerst" there did not compile)
  std::string minimaGradientInit{"min"};
  // findLineEndpoints(): walk along the fitted line
  double endpointStep{0.05};              ///< [mm] step of the walk
  // fitAlphaEnd4(): straight line fit of the pixels on the alpha side of the vertex
  std::string fitOption{"QEMS"};          ///< TGraph::Fit option
  double fitDirectionX1{-10.0};           ///< x [mm] of the 1st direction point on the fitted line (vertex side)
  double fitDirectionX2{44.0};            ///< x [mm] of the 2nd direction point on the fitted line (alpha side)
  double failedFitValue{-1000.0};         ///< coordinates of all points when the fit fails (TFitResultPtr == -1)
  // random dithering of the 2D points by +- half a bin (findImprovedMinima4)
  bool ditheringEnabled{true};
  double ditherTimeFraction{0.5};         ///< +- ditherTimeFraction * time bin width [mm]
  double ditherStripWidth{1.5};           ///< [mm] strip width used for dithering (original: constant 1.5 mm)
  double ditherStripFraction{0.5};        ///< +- ditherStripFraction * ditherStripWidth
};

/// MODULE 3: 3D geometry
struct Geometry3DConfig {
  bool swapIfCarbonLonger{true};          ///< isFlipped: swap alpha and carbon end if |C-V| > |A-V| (original: yes)
};

/// reconstruction.algorithm = hybrid: TPCReco vertex + shuAnalysis arms
struct HybridConfig {
  /// 3D vertex of the event: "tpcreco" = vertex of the TPCReco dE/dx fit (start of its ALPHA segment);
  /// "shu" = the shuAnalysis 3D vertex built from the 2D fits seeded by the projected TPCReco vertex
  std::string vertex3D{"tpcreco"};
  /// seed the 2D fits of each plane with the projected TPCReco vertex instead of the charge-gradient
  /// vertex candidate of findMinima() (the alpha-side line fit then starts at the TPCReco vertex)
  bool seed2DFits{true};
};

/// random numbers of the dithering
struct RandomConfig {
  unsigned int seed{0};                   ///< TRandom3 seed; 0 = time(NULL) (original behaviour)
  bool perEventSeed{false};               ///< reseed for every event from (seed, runId, eventId): the same event gives
                                          ///< the same result in any order (e.g. GUI); off = one random stream per run
};

/// extra event variables
struct TriggerConfig {
  double beamTriggerYCenter{65.0};        ///< HasTriggerInYRange(U, 65, 5) of the original
  double beamTriggerYWidth{5.0};
};

/// quantities of the standard TPCReco output that shuAnalysis does not have (computed with TPCReco tools)
struct TPCRecoCompatConfig {
  bool dEdxFit{true};                     ///< TPCReco dE/dx fit of the shu 2-prong track (vertex constrained to the
                                          ///< shu vertex, geometry NOT changed): dEdxFitLoss, dEdxFitSigma, GUI profile
  bool chargeRatio{true};                 ///< R = Q/(G_raw E_dep), E_dep from the shu ranges (needs a gain table)
};

/// MODULE 4: output
struct OutputConfig {
  bool writeShuTree{true};                ///< tpcReco: tree with the branches of the original shuAnalysis tree
  std::string shuTreeName{"shuTree"};     ///< its name (the original program called it "tree")
  bool trackTreeBranch{true};             ///< tpcReco: extra branch "shu" in the trackTree
  int flushEvery{200};                    ///< TTree::FlushBaskets() every N entries (original: 200)
};

/// MODULE 4: visualization (draw mode of the original, tpcReco develMode canvases)
struct VisualizationConfig {
  double roiFraction{0.2};                ///< setROI(): projections above roiFraction*maximum
  int roiMarginX{122};                    ///< setROI(): margins [bins]
  int roiMarginY{50};
  int roiXFirst{-80};                     ///< setROI(): final X range [bins] (the original overrides the X range)
  int roiXLast{800};
  std::string drawOption{"colz21"};
  bool develCanvas{true};                 ///< tpcReco with display.develMode: canvas of the original draw mode per event
};

struct ShuConfig {
  DenoisingConfig denoising;
  Track2DConfig track2D;
  Geometry3DConfig geometry3D;
  HybridConfig hybrid;
  RandomConfig random;
  TriggerConfig trigger;
  TPCRecoCompatConfig tpcreco;
  OutputConfig output;
  VisualizationConfig visualization;
  int verbose{0};                         ///< 0: quiet, 1: one line per event, 2: printout of the original print mode

  /// values from a ptree (missing keys keep the default value; unknown keys give a warning)
  static ShuConfig fromPtree(const boost::property_tree::ptree & aTree);
  /// values from a JSON file (resolved with ResourcePath); empty name = defaults
  static ShuConfig fromJsonFile(const std::string & fileName);
  /// all values as a ptree (the same layout as the JSON file)
  boost::property_tree::ptree toPtree() const;
  void print(std::ostream & out) const;
};

} // namespace shu
#endif // TPCRECO_RECONSTRUCTION_SHU_CONFIG_H_
