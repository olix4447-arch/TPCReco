#ifndef TPCRECO_RECONSTRUCTION_SHU_PIPELINE_H_
#define TPCRECO_RECONSTRUCTION_SHU_PIPELINE_H_
////////////////////////////////////////////////////////////////////////////////
// shuAnalysis (version 2) - MODULE 4: pipeline control, reprojection,
// visualization and I/O
//
//  ShuPipeline         runs MODULES 1-3 on one event (the body of mainloop() of the
//                      original program), converts the result to a TPCReco Track3D,
//                      reprojects the 3D points (reProject) and draws the event
//                      (draw mode of the original).
//  ShuEventClock       time since the previous event (deltaTimeSec of the original).
//  ShuTreeWriter       tree with the branches of the original output tree ("tree"
//                      of BATCH_*.root), one entry per processed event.
//  ShuTrackTreeBranch  extra branch "shu" of the tpcReco trackTree.
//
// Data flow of one event:
//   EventTPC --get2DProjection(DIR_TIME_U/V/W, none, mm)--> 3 raw histograms
//   --MODULE 1 processHistograms--> 3 clean clusters (+ masks, status)
//   --MODULE 2 findImprovedMinima4 (U, V, W)--> 3 x PlanePoints
//   --MODULE 3 build3D--> vertex, alpha end, carbon end (pair, isFlipped)
//   --MODULE 4--> ShuEventResult --> Track3D (ALPHA + CARBON_12 segments) / trees
////////////////////////////////////////////////////////////////////////////////
#include <array>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include <TH2D.h>
#include <TLine.h>
#include <TRandom3.h>
#include <TString.h>
#include <TVector3.h>

#include "TPCReco/ShuConfig.h"
#include "TPCReco/ShuDenoising.h"
#include "TPCReco/ShuTrack2D.h"
#include "TPCReco/ShuGeometry3D.h"
#include "TPCReco/Track3D.h"

class EventTPC;
class GeometryTPC;
class TCanvas;
class TTree;

namespace shu {

/// Everything shuAnalysis computes for one event. The initial values are those of the original
/// program for an event that is skipped (no charge island in at least one plane).
struct ShuEventResult {
  bool processed{false};               ///< reconstruct() was run for this event
  bool skipped{false};                 ///< no island in at least one plane: no 2D/3D reconstruction
  long runId{-1};
  long eventId{-1};
  double unixTimeSec{0};               ///< absolute event time [s]
  PlaneHistos clean;                   ///< clean clusters U, V, W (time [mm] x strip [mm])
  std::array<PlanePoints, 3> planes;   ///< 2D results U, V, W
  Event3D event3D;                     ///< 3D result
  std::array<double, 3> chargeAlpha{{-12345.6, -12345.6, -12345.6}};  ///< charge on the alpha side of the 2D vertex
  std::array<double, 3> chargeCarbon{{-12345.6, -12345.6, -12345.6}}; ///< charge on the carbon side
  std::array<double, 3> litPixels{{-12345.6, -12345.6, -12345.6}};    ///< number of non-zero bins of the clean clusters
  /// ORIGINAL definition, kept for compatibility: computed AFTER processHistograms() on the input
  /// histograms, which hold the island masks by then (-1 in the largest island): raw_total_charge =
  /// -(number of island pixels U+V+W), raw_max_charge = maximum of the (non-positive) mask sums per time bin
  double raw_max_charge{-12345.6};
  double raw_total_charge{-12345.6};
  /// NEW: the same quantities on the unprocessed projections (what the names of the original promise)
  double rawInput_max_charge{-12345.6};
  double rawInput_total_charge{-12345.6};
  double cluster_max_charge{-12345.6}; ///< maximum over time bins of the U+V+W clean charge
  double cluster_total_charge{-12345.6};
  bool beamTrigger{false};             ///< charge of the clean U cluster at strip position 65+-5 mm (HasTriggerInYRange)
  /// hybrid algorithm: 0 = shuAnalysis vertex (no external vertex), 1 = TPCReco vertex used
  int vertexSource{0};
  TVector3 tpcrecoVertex{-12345.6, -12345.6, -12345.6}; ///< external (TPCReco) vertex given to reconstruct()
};

/// Pipeline of the shuAnalysis reconstruction (the event loop is done by the caller:
/// TrackBuilder in tpcReco / tpcWebGUI, or a stand-alone program)
class ShuPipeline {
public:
  explicit ShuPipeline(const ShuConfig & aConfig = ShuConfig());

  void setGeometry(std::shared_ptr<GeometryTPC> aGeometryPtr) { myGeometryPtr = aGeometryPtr; }
  const ShuConfig & getConfig() const { return myConfig; }
  unsigned int getSeed() const { return mySeed; }

  /// shuAnalysis reconstruction of the event (MODULES 1-3). externalVertex (hybrid algorithm): 3D vertex
  /// from another reconstruction (TPCReco); with hybrid.seed2DFits it replaces the vertex candidate of the
  /// 2D fits in each plane (projected to time / strip position), with hybrid.vertex3D = "tpcreco" it is
  /// also the 3D vertex of the result
  const ShuEventResult & reconstruct(EventTPC & aEvent, const TVector3 * externalVertex = nullptr);
  const ShuEventResult & getResult() const { return myResult; }

  /// TPCReco track of a result: segment 1 = ALPHA (vertex -> alpha end), segment 2 = CARBON_12
  /// (vertex -> carbon end), as the standard reconstruction of a 12C + alpha event; empty for a
  /// skipped event. recHits = U, V, W hits used for the TPCReco quantities (charge, losses, widths).
  Track3D makeTrack3D(const ShuEventResult & aResult, const std::vector<TH2D> & recHits) const;

  /// reProject(): lines (time [mm], strip position [mm]) vertex -> carbon end ("short") and
  /// vertex -> alpha end ("long"): [U short, U long, V short, V long, W short, W long]
  static std::array<TLine, 6> reProject(const TVector3 & alpha, const TVector3 & carbon, const TVector3 & vertex,
                                        const GeometryTPC & aGeometry);

  /// canvas of the draw mode of the original (3x2: clean clusters with the 2D points and the
  /// reprojected 3D track, time projections); the drawn objects belong to the canvas
  void drawEvent(TCanvas & aCanvas, const ShuEventResult & aResult) const;

  /// printout of a result: verbose 1 = one line, 2 = the print mode of the original
  static void print(std::ostream & out, const ShuEventResult & aResult, int verbose);

private:
  /// setROI() of the original (axis ranges for drawing)
  void setROI(TH2D & hist) const;

  ShuConfig myConfig;
  std::shared_ptr<GeometryTPC> myGeometryPtr;
  unsigned int mySeed{0};
  TRandom3 myRandom;
  ShuEventResult myResult;
};

/// time since the previous event (deltaTimeSec of the original: 0 for the first event)
class ShuEventClock {
public:
  double update(double unixTimeSec);
private:
  bool isFirst{true};
  double lastTimestamp{0};
};

/// Tree with the branches of the original output tree (same names and types), plus the new
/// branches cart_VW_Save, beamtrigger_65_5, rawInput_max_charge, rawInput_total_charge, distanceUV,
/// distanceUW, distanceVW, fitStatusU, fitStatusV, fitStatusW. Made in the current ROOT directory.
class ShuTreeWriter {
public:
  ShuTreeWriter(const std::string & treeName, const std::string & fileName, int flushEvery);
  ShuTreeWriter(const ShuTreeWriter &) = delete;
  ShuTreeWriter & operator=(const ShuTreeWriter &) = delete;
  /// one entry; entry = file entry of the event (eventIndex), deltaTimeSec from ShuEventClock
  void fill(const ShuEventResult & aResult, long entry, double deltaTimeSec);
  TTree * getTree() const { return myTree; }
  long getNFilled() const { return nFilled; }

private:
  TTree *myTree{nullptr}; // owned by the ROOT directory
  long nFilled{0};
  int myFlushEvery{200};
  // branch variables, names of the original
  int eventIndex{-1}, eventID{-1};
  double raw_max_charge{0}, raw_total_charge{0}, cluster_max_charge{0}, cluster_total_charge{0};
  TVector3 vCarbon, vAlpha, vVertex;
  double chi2pdof1{0}, chi2pdof2{0};
  double chargeAlphaU{0}, chargeAlphaV{0}, chargeAlphaW{0};
  double chargeCarbonU{0}, chargeCarbonV{0}, chargeCarbonW{0};
  double deltaTimeSec{0};
  double totalNumberLitPixelsU{0}, totalNumberLitPixelsV{0}, totalNumberLitPixelsW{0};
  PlanePoints::Tuple pointsU_Save, pointsV_Save, pointsW_Save;
  Cartesian3D::Tuple cart_UV_Save, cart_UW_Save, cart_VW_Save;
  bool skipped{false};
  double chi2pdofU{0}, chi2pdofV{0}, chi2pdofW{0};
  TString selected, filename;
  bool trackFoundU{true}, trackFoundV{true}, trackFoundW{true};
  long runId_saved{0};
  bool isFlipped{false};
  // new branches
  bool beamtrigger_65_5{false};
  double rawInput_max_charge{0}, rawInput_total_charge{0};
  double distanceUV{0}, distanceUW{0}, distanceVW{0};
  int fitStatusU{0}, fitStatusV{0}, fitStatusW{0};
  int vertexSource{0};
  TVector3 tpcrecoVertex;
};

/// extra branch of the tpcReco trackTree with the shuAnalysis variables (Double_t leaves)
class ShuTrackTreeBranch {
public:
  static constexpr int nLeaves = 36;
  /// names of the leaves, in the order of the values
  static const std::array<const char *, nLeaves> & leafNames();
  void attach(TTree * aTree, const std::string & branchName = "shu");
  void set(const ShuEventResult & aResult, long entry, double deltaTimeSec);
private:
  std::array<double, nLeaves> myValues{};
};

} // namespace shu
#endif // TPCRECO_RECONSTRUCTION_SHU_PIPELINE_H_
