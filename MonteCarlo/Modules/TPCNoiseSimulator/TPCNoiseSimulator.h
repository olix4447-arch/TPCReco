#ifndef TPCSOFT_TPCNOISESIMULATOR_H
#define TPCSOFT_TPCNOISESIMULATOR_H

#include <complex>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include <TRandom3.h>

#include "TPCReco/GeometryTPC.h"
#include "TPCReco/StripTPC.h"
#include "TPCReco/VModule.h"

/// Electronic noise and crosstalk of the GET readout added to the digitized MC event.
///
/// Placed after TPCDigitizerSRC / TPCDigitizerRandom. It replaces the (noiseless, pedestal subtracted)
/// PEventTPC charge map by the map that TPCReco makes from data: every connected strip and every time
/// cell MinSignalCell..MaxSignalCell is filled with
///     noise + signal + crosstalk - (mean of signal + crosstalk over cells MinPedestalCell..MaxPedestalCell),
/// clipped at the 12-bit ADC saturation (4095 - raw pedestal of the channel).
/// The per-track maps used by Track3DBuilder (true RecHits) are not changed: the truth stays noiseless.
///
/// The noise profile (ROOT file) is made from data with shu_tools/noise/noise_extract.py.
/// Models ("Model"):
///   "overlay"    (C) real noise blocks of the data (64 channels of one AGET, processed domain), picked per
///                AGET position; "OverlayMode": "block" (independent), "asad" (blocks of one data event for
///                the 4 AGETs of an AsAd when available), "event" (one data event for all AGETs when available)
///   "spectral"   (B) Gaussian noise with the measured intrinsic PSD of every channel plus the four AGET-coherent
///                components of every AsAd drawn with their measured 4x4 cross-spectral matrix
///   "parametric" (A) white noise shaped by the AGET response (fitted peaking time), variance from a per-plane
///                strip-length law, white floor, one coherent component per AGET with a parametric spectrum
/// Components:
///   "EnableThermalNoise" channel-independent noise (thermal / shot noise of the preamplifier and SCA)
///   "EnableFPNNoise"     AGET-coherent noise (residual of the FPN subtraction, common mode)
///   "EnableCrosstalk"    signal-induced crosstalk: alpha*A(t) + beta*dA/dt with A = sum of the signals of
///                        the strips of the other planes crossing the strip (cross), of the other channels of
///                        the same AGET (chip) and of all other channels (rest)
///   "EnableSaturation"   12-bit saturation
///   "EnableStripSaturation" (default false) loss of charge that grows with the charge collected by one readout channel.
///                        With S(t) = charge of the channel collected until the time cell t [ADC summed over cells]:
///                            S'(t) = S / (1 + (S / StripSaturationCharge)^StripSaturationPower)^(1 / StripSaturationPower)
///                        and the signal of the cell is S'(t) - S'(t-1). Applied before crosstalk, noise and 12-bit saturation.
///                        "StripSaturationPower" 1 (default): q = q0 / (1 + q0 / Qs), the form seen in the 2026 data.
///                        "StripSaturationMode": "cumulative" (default, later charge loses more) or "total" (all cells of
///                        the channel scaled by the same factor, the pulse shape does not change)
///   "PlaneGainU", "PlaneGainV", "PlaneGainW" (default 1) relative gains of the planes, applied before the strip saturation
///   "Seed"               seed of the private random generator of the module; 0 (default) = derived from the state
///                        of gRandom after the Generator initialization without drawing from it, so the generated
///                        events are identical with and without this module (paired comparisons) and every job
///                        (RandomSeed) gets its own noise
class TPCNoiseSimulator : public fwk::VModule {
public:
  EResultFlag Init(boost::property_tree::ptree config) override;
  EResultFlag Process(ModuleExchangeSpace &event) override;
  EResultFlag Finish() override;

private:
  enum class Model { overlay, spectral, parametric };
  enum class OverlayMode { block, asad, event };
  static constexpr int kCells = 512;   // AGET time cells
  static constexpr int kSynth = 1024;  // synthesis length of the spectral models (no wrap-around in 512 cells)
  static constexpr int kBins = 257;    // frequency bins of the profile (512-point FFT)

  void loadProfile(const std::string &path);
  void buildCrossing();
  void prepareSpectral();
  void generateSpectral(std::vector<double> &noise);
  void generateOverlay(std::vector<double> &noise);
  void applyStripSaturation(std::vector<double> &signal, const std::vector<int> &active) const;
  void addCrosstalk(const std::vector<double> &signal, const std::vector<int> &active, std::vector<double> &out) const;
  static void fft(std::vector<std::complex<double> > &a, bool inverse);
  int channelIndex(int asad, int aget, int normch) const { return (asad * 4 + aget) * 64 + normch; }

  // configuration
  std::string profilePath;
  Model model{Model::overlay};
  OverlayMode overlayMode{OverlayMode::asad};
  bool enableThermal{true}, enableFPN{true}, enableCrosstalk{true}, enableSaturation{true};
  bool enableStripSaturation{false}, stripSaturationCumulative{true};
  double stripSaturationCharge{0}, stripSaturationPower{1.0}; // [ADC summed over time cells], exponent
  double planeGain[3]{1.0, 1.0, 1.0};                         // U, V, W
  double noiseScale{1.0}, crosstalkScale{1.0}, quantization{0.125};
  int minPedCell{5}, maxPedCell{25}, minSigCell{5}, maxSigCell{506};
  int profMinSigCell{5}, profMaxSigCell{506};
  double samplingRate{25.0}; // [MHz]

  // channels: index = (asad*4 + aget)*64 + AGET channel (0-63)
  int nAsad{0}, nChan{0};
  std::vector<std::shared_ptr<StripTPC> > strips; // nullptr = not connected
  std::map<std::tuple<int, int, int>, int> chanByStrip; // (dir, section, strip) -> channel
  std::vector<double> pedRaw;                      // raw pedestal level [ADC]
  std::vector<std::vector<double> > psdIntrinsic;  // [channel][kBins] (spectral model)
  std::vector<double> csdRe, csdIm;                // [asad][g1][g2][kBins] AGET-mode cross spectra
  // Model A
  double aWhite{0}, aCohA{0}, aCohFc{1}, aCohW{0};
  std::vector<double> aShape, aLawVar0, aLawKL2;
  // synthesis tables on the kSynth grid
  std::vector<std::vector<double> > intrinsicAmp;  // [channel][kSynth/2+1]
  std::vector<std::vector<double> > cohFactor;     // [asad][(kSynth/2+1)*64] real 8x8 factor per bin
  // overlay library
  struct Block { int event, asad, aget; std::vector<float> v; };
  std::vector<Block> library;
  std::vector<std::vector<int> > blocksByPosition;            // [asad*4+aget] -> blocks
  std::map<int, std::map<int, int> > blocksByEvent;          // event -> (position -> block)
  std::vector<int> libraryEvents;
  int libCells{0};
  // crosstalk
  double alphaCross{0}, alphaChip{0}, alphaRest{0}, betaCross{0}, betaChip{0};
  std::vector<std::vector<int> > crossList;                   // channels crossing a channel
  std::vector<unsigned char> crossFlag;                       // [nChan*nChan]
  unsigned long nEvents{0};
  std::unique_ptr<TRandom3> rng;   // private generator: the physics events are the same with and without noise

  REGISTER_MODULE(TPCNoiseSimulator)
};

#endif // TPCSOFT_TPCNOISESIMULATOR_H
