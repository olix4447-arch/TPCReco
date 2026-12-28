#include "TPCNoiseSimulator.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

#include <boost/property_tree/json_parser.hpp>

#include <TFile.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TObjString.h>
#include <TRandom.h>
#include <TTree.h>

#include "TPCReco/ConfigManager.h"

namespace {

template <typename T> T optScalar(const boost::property_tree::ptree &config, const std::string &key, T defaultValue) {
  return config.get_optional<std::string>(key) ? ConfigManager::getScalar<T>(config, key) : defaultValue;
}

bool optBool(const boost::property_tree::ptree &config, const std::string &key, bool defaultValue) {
  auto v = config.get_optional<bool>(key);
  return v ? *v : defaultValue;
}

// intersection of the segments p0-p1 and q0-q1
bool segmentsCross(double px0, double py0, double px1, double py1, double qx0, double qy0, double qx1, double qy1) {
  const double rx = px1 - px0, ry = py1 - py0, sx = qx1 - qx0, sy = qy1 - qy0;
  const double rxs = rx * sy - ry * sx;
  if (std::fabs(rxs) < 1e-9) return false;
  const double qpx = qx0 - px0, qpy = qy0 - py0;
  const double t = (qpx * sy - qpy * sx) / rxs;
  const double u = (qpx * ry - qpy * rx) / rxs;
  return t >= 0 && t <= 1 && u >= 0 && u <= 1;
}

} // namespace

////////////////////////////////////////////////////////////////////////////////
fwk::VModule::EResultFlag TPCNoiseSimulator::Init(boost::property_tree::ptree config) {
  profilePath = config.get<std::string>("NoiseProfile");
  const auto modelName = config.get<std::string>("Model", "overlay");
  if (modelName == "overlay" || modelName == "C") model = Model::overlay;
  else if (modelName == "spectral" || modelName == "B") model = Model::spectral;
  else if (modelName == "parametric" || modelName == "A") model = Model::parametric;
  else throw std::runtime_error("TPCNoiseSimulator: unknown Model '" + modelName + "' (overlay, spectral, parametric)");
  const auto modeName = config.get<std::string>("OverlayMode", "asad");
  if (modeName == "block") overlayMode = OverlayMode::block;
  else if (modeName == "asad") overlayMode = OverlayMode::asad;
  else if (modeName == "event") overlayMode = OverlayMode::event;
  else throw std::runtime_error("TPCNoiseSimulator: unknown OverlayMode '" + modeName + "' (block, asad, event)");
  enableThermal = optBool(config, "EnableThermalNoise", true);
  enableFPN = optBool(config, "EnableFPNNoise", true);
  enableCrosstalk = optBool(config, "EnableCrosstalk", true);
  enableSaturation = optBool(config, "EnableSaturation", true);
  enableStripSaturation = optBool(config, "EnableStripSaturation", false);
  stripSaturationCharge = optScalar<double>(config, "StripSaturationCharge", 0.0);
  stripSaturationPower = optScalar<double>(config, "StripSaturationPower", 1.0);
  const auto stripMode = config.get<std::string>("StripSaturationMode", "cumulative");
  if (stripMode != "cumulative" && stripMode != "total")
    throw std::runtime_error("TPCNoiseSimulator: unknown StripSaturationMode '" + stripMode + "' (cumulative, total)");
  stripSaturationCumulative = stripMode == "cumulative";
  if (enableStripSaturation && (stripSaturationCharge <= 0 || stripSaturationPower <= 0))
    throw std::runtime_error("TPCNoiseSimulator: EnableStripSaturation needs StripSaturationCharge > 0 and StripSaturationPower > 0");
  planeGain[0] = optScalar<double>(config, "PlaneGainU", 1.0);
  planeGain[1] = optScalar<double>(config, "PlaneGainV", 1.0);
  planeGain[2] = optScalar<double>(config, "PlaneGainW", 1.0);
  noiseScale = optScalar<double>(config, "NoiseScale", 1.0);
  crosstalkScale = optScalar<double>(config, "CrosstalkScale", 1.0);
  quantization = optScalar<double>(config, "Quantization", 0.125);   // [ADC]: smaller output files, far below the noise
  // private random generator (gRandom is not used: the physics events do not depend on this module)
  const long seedConfig = optScalar<int>(config, "Seed", 0);
  const unsigned long seed = seedConfig > 0 ? (unsigned long)seedConfig
                                            : (static_cast<unsigned long>(gRandom->GetSeed()) * 2654435761UL + 7919UL) % 4294967291UL + 1;
  rng = std::make_unique<TRandom3>(seed);

  loadProfile(profilePath);
  // processing cells: default = cells of the profile; must be those of the reconstruction (pedestal.* options)
  minPedCell = optScalar<int>(config, "MinPedestalCell", minPedCell);
  maxPedCell = optScalar<int>(config, "MaxPedestalCell", maxPedCell);
  minSigCell = optScalar<int>(config, "MinSignalCell", minSigCell);
  maxSigCell = optScalar<int>(config, "MaxSignalCell", maxSigCell);
  minSigCell = std::max(minSigCell, 2);
  maxSigCell = std::min(maxSigCell, 509);
  if (minPedCell < 0 || maxPedCell >= kCells || minPedCell > maxPedCell || minSigCell > maxSigCell)
    throw std::runtime_error("TPCNoiseSimulator: invalid pedestal / signal cell range");
  if (model == Model::overlay && (minSigCell < profMinSigCell || maxSigCell > profMaxSigCell || minPedCell < profMinSigCell ||
                                  maxPedCell > profMaxSigCell))
    throw std::runtime_error("TPCNoiseSimulator: the overlay library covers cells " + std::to_string(profMinSigCell) + "-" +
                             std::to_string(profMaxSigCell) + " only: extract the profile with the signal cells of the reconstruction");
  if (std::fabs(samplingRate - geometry->GetSamplingRate()) > 1e-6)
    std::cout << "TPCNoiseSimulator: WARNING: profile sampling " << samplingRate << " MHz, geometry " << geometry->GetSamplingRate()
              << " MHz" << std::endl;
  buildCrossing();
  if (model != Model::overlay) prepareSpectral();

  std::cout << "TPCNoiseSimulator: profile " << profilePath << "\n  model "
            << (model == Model::overlay ? "overlay (C)" : model == Model::spectral ? "spectral (B)" : "parametric (A)")
            << ", thermal " << enableThermal << ", FPN/coherent " << enableFPN << ", crosstalk " << enableCrosstalk
            << ", saturation " << enableSaturation << ", noise scale " << noiseScale << ", crosstalk scale " << crosstalkScale
            << ", seed " << seed
            << "\n  strip saturation " << enableStripSaturation << ": charge " << stripSaturationCharge << ", power " << stripSaturationPower
            << ", mode " << stripMode << "; plane gains " << planeGain[0] << " " << planeGain[1] << " " << planeGain[2]
            << "\n  cells: pedestal " << minPedCell << "-" << maxPedCell << ", signal " << minSigCell << "-" << maxSigCell
            << "\n  crosstalk: alpha_cross " << alphaCross << ", alpha_chip " << alphaChip << ", alpha_rest " << alphaRest
            << ", beta_cross " << betaCross << ", beta_chip " << betaChip;
  if (model == Model::overlay) std::cout << "\n  overlay library: " << library.size() << " blocks, " << libraryEvents.size() << " data events";
  std::cout << std::endl;
  return fwk::VModule::eSuccess;
}

////////////////////////////////////////////////////////////////////////////////
void TPCNoiseSimulator::loadProfile(const std::string &path) {
  TFile f(path.c_str(), "READ");
  if (f.IsZombie()) throw std::runtime_error("TPCNoiseSimulator: cannot open noise profile " + path);
  // summary (processing cells, sampling, crosstalk) as JSON
  auto *js = dynamic_cast<TObjString *>(f.Get("profile_json"));
  if (!js) throw std::runtime_error("TPCNoiseSimulator: " + path + " is not a noise_extract.py profile");
  boost::property_tree::ptree pj;
  std::istringstream ss(js->GetString().Data());
  boost::property_tree::read_json(ss, pj);
  minPedCell = pj.get<int>("processing.minPedestalCell");
  maxPedCell = pj.get<int>("processing.maxPedestalCell");
  minSigCell = profMinSigCell = pj.get<int>("processing.minSignalCell");
  maxSigCell = profMaxSigCell = pj.get<int>("processing.maxSignalCell");
  samplingRate = pj.get<double>("sampling_MHz");

  // channels
  auto *tc = dynamic_cast<TTree *>(f.Get("channels"));
  if (!tc) throw std::runtime_error("TPCNoiseSimulator: no channels tree in " + path);
  Int_t asad, aget, normch, dir, section, strip, connected;
  Double_t pedraw, psd[kBins];
  tc->SetBranchAddress("asad", &asad); tc->SetBranchAddress("aget", &aget); tc->SetBranchAddress("normch", &normch);
  tc->SetBranchAddress("dir", &dir); tc->SetBranchAddress("section", &section); tc->SetBranchAddress("strip", &strip);
  tc->SetBranchAddress("connected", &connected); tc->SetBranchAddress("pedraw", &pedraw); tc->SetBranchAddress("psd_int", psd);
  nChan = tc->GetEntries();
  nAsad = nChan / 256;
  strips.assign(nChan, nullptr);
  pedRaw.assign(nChan, 0.0);
  psdIntrinsic.assign(nChan, std::vector<double>(kBins, 0.0));
  for (int i = 0; i < nChan; ++i) {
    tc->GetEntry(i);
    const int ch = channelIndex(asad, aget, normch);
    pedRaw[ch] = pedraw;
    std::copy(psd, psd + kBins, psdIntrinsic[ch].begin());
    if (!connected) continue;
    auto s = geometry->GetStripByAget(0, asad, aget, normch);
    if (!s || s->Dir() != dir || s->Section() != section || s->Num() != strip) {
      std::ostringstream msg;
      msg << "TPCNoiseSimulator: channel map of the profile (AsAd " << asad << " AGET " << aget << " channel " << normch
          << ") differs from the geometry";
      throw std::runtime_error(msg.str());
    }
    strips[ch] = s;
    chanByStrip[std::make_tuple(dir, section, strip)] = ch;
  }

  // AGET-mode cross spectra
  auto *th = dynamic_cast<TTree *>(f.Get("coherent"));
  if (!th) throw std::runtime_error("TPCNoiseSimulator: no coherent tree in " + path);
  std::vector<Double_t> re(16 * kBins), im(16 * kBins);
  th->SetBranchAddress("csd_re", re.data()); th->SetBranchAddress("csd_im", im.data());
  csdRe.assign(nAsad * 16 * kBins, 0.0); csdIm.assign(nAsad * 16 * kBins, 0.0);
  for (int a = 0; a < std::min<Long64_t>(nAsad, th->GetEntries()); ++a) {
    th->GetEntry(a);
    std::copy(re.begin(), re.end(), csdRe.begin() + a * 16 * kBins);
    std::copy(im.begin(), im.end(), csdIm.begin() + a * 16 * kBins);
  }

  // Model A
  if (auto *ta = dynamic_cast<TTree *>(f.Get("modelA"))) {
    Double_t white, ca, cfc, cw, shape[kBins], var0[4], kl2[4];
    ta->SetBranchAddress("white_psd", &white); ta->SetBranchAddress("shape", shape);
    ta->SetBranchAddress("coh_a", &ca); ta->SetBranchAddress("coh_fc", &cfc); ta->SetBranchAddress("coh_w", &cw);
    ta->SetBranchAddress("law_var0", var0); ta->SetBranchAddress("law_kL2", kl2);
    ta->GetEntry(0);
    aWhite = white; aCohA = ca; aCohFc = cfc; aCohW = cw;
    aShape.assign(shape, shape + kBins);
    aLawVar0.assign(var0, var0 + 4); aLawKL2.assign(kl2, kl2 + 4);
  } else if (model == Model::parametric) {
    throw std::runtime_error("TPCNoiseSimulator: no modelA tree in " + path);
  }

  // crosstalk
  if (auto *tx = dynamic_cast<TTree *>(f.Get("crosstalk"))) {
    Double_t ac, ah, ar, bc, bh;
    tx->SetBranchAddress("alpha_cross", &ac); tx->SetBranchAddress("alpha_chip", &ah); tx->SetBranchAddress("alpha_rest", &ar);
    tx->SetBranchAddress("beta_cross", &bc); tx->SetBranchAddress("beta_chip", &bh);
    tx->GetEntry(0);
    alphaCross = ac; alphaChip = ah; alphaRest = ar; betaCross = bc; betaChip = bh;
  } else if (enableCrosstalk) {
    std::cout << "TPCNoiseSimulator: WARNING: the profile has no crosstalk coefficients, crosstalk disabled" << std::endl;
    enableCrosstalk = false;
  }

  // overlay library
  if (model == Model::overlay) {
    auto *tl = dynamic_cast<TTree *>(f.Get("library"));
    if (!tl || tl->GetEntries() == 0) throw std::runtime_error("TPCNoiseSimulator: no overlay library in " + path);
    libCells = profMaxSigCell - profMinSigCell + 1;
    Int_t ev, la, lg;
    std::vector<Short_t> data(64 * libCells);
    tl->SetBranchAddress("event", &ev); tl->SetBranchAddress("asad", &la); tl->SetBranchAddress("aget", &lg);
    tl->SetBranchAddress("data", data.data());
    blocksByPosition.assign(nAsad * 4, {});
    std::set<int> events;
    for (Long64_t i = 0; i < tl->GetEntries(); ++i) {
      tl->GetEntry(i);
      Block b{ev, la, lg, std::vector<float>(64 * libCells)};
      for (int k = 0; k < 64 * libCells; ++k) b.v[k] = data[k] / 8.0f;
      const int pos = la * 4 + lg;
      blocksByPosition.at(pos).push_back(library.size());
      blocksByEvent[ev][pos] = library.size();
      events.insert(ev);
      library.push_back(std::move(b));
    }
    libraryEvents.assign(events.begin(), events.end());
    for (int pos = 0; pos < nAsad * 4; ++pos)
      if (blocksByPosition[pos].empty())
        throw std::runtime_error("TPCNoiseSimulator: no overlay block for AsAd " + std::to_string(pos / 4) + " AGET " +
                                 std::to_string(pos % 4));
  }
}

////////////////////////////////////////////////////////////////////////////////
void TPCNoiseSimulator::buildCrossing() {
  crossList.assign(nChan, {});
  crossFlag.assign((size_t)nChan * nChan, 0);
  for (int i = 0; i < nChan; ++i) {
    if (!strips[i]) continue;
    const auto a0 = strips[i]->Start(), a1 = strips[i]->End();
    for (int j = i + 1; j < nChan; ++j) {
      if (!strips[j] || strips[j]->Dir() == strips[i]->Dir()) continue;
      const auto b0 = strips[j]->Start(), b1 = strips[j]->End();
      if (segmentsCross(a0.X(), a0.Y(), a1.X(), a1.Y(), b0.X(), b0.Y(), b1.X(), b1.Y())) {
        crossList[i].push_back(j);
        crossList[j].push_back(i);
        crossFlag[(size_t)i * nChan + j] = crossFlag[(size_t)j * nChan + i] = 1;
      }
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
// Synthesis tables: amplitudes of the intrinsic noise and real 8x8 factors of the AGET-mode
// cross-spectral matrices on the kSynth grid (linear interpolation of the 257-bin profile grid).
// Convention (one-sided PSD P [ADC^2/MHz]): X_k = sqrt(P(f_k) fs N / 4) (xi1 + i xi2), x = IDFT(X)/N.
void TPCNoiseSimulator::prepareSpectral() {
  const int nK = kSynth / 2 + 1;
  const double fs = samplingRate;
  auto interp = [&](const double *p, int k) {   // p on the 257-bin grid, value at synthesis bin k
    const double x = k * (kBins - 1.0) / (nK - 1.0);
    const int i0 = std::min((int)x, kBins - 2);
    const double w = x - i0;
    return p[i0] * (1 - w) + p[i0 + 1] * w;
  };
  std::vector<double> psdA;   // Model A coherent spectrum
  if (model == Model::parametric) {
    psdA.resize(kBins);
    for (int b = 0; b < kBins; ++b) {
      const double f = b * fs / (2.0 * (kBins - 1));
      psdA[b] = aCohA / (1.0 + (f / aCohFc) * (f / aCohFc)) + aCohW;
    }
  }
  intrinsicAmp.assign(nChan, std::vector<double>(nK, 0.0));
  for (int ch = 0; ch < nChan; ++ch) {
    std::vector<double> p(kBins);
    if (model == Model::parametric) {
      int plane = 3;
      double length = 0;
      if (strips[ch]) { plane = strips[ch]->Dir(); length = strips[ch]->Length(); }
      const double var = aLawVar0.at(plane) + aLawKL2.at(plane) * length * length;
      for (int b = 0; b < kBins; ++b) p[b] = var * aShape[b] + aWhite;
    } else {
      p = psdIntrinsic[ch];
    }
    for (int k = 1; k < nK - 1; ++k) intrinsicAmp[ch][k] = std::sqrt(std::max(interp(p.data(), k), 0.0) * fs * kSynth / 4.0);
  }
  cohFactor.assign(nAsad, std::vector<double>(nK * 64, 0.0));
  for (int a = 0; a < nAsad; ++a) {
    for (int k = 1; k < nK - 1; ++k) {
      // M = A + iB (4x4 Hermitian), covariance of [Re z; Im z] = (1/2) [[A, -B], [B, A]]
      double A4[4][4], B4[4][4];
      for (int g1 = 0; g1 < 4; ++g1)
        for (int g2 = 0; g2 < 4; ++g2) {
          if (model == Model::parametric) {
            A4[g1][g2] = (g1 == g2) ? interp(psdA.data(), k) : 0.0;
            B4[g1][g2] = 0.0;
          } else {
            const size_t off = ((size_t)a * 16 + g1 * 4 + g2) * kBins;
            A4[g1][g2] = interp(&csdRe[off], k);
            B4[g1][g2] = interp(&csdIm[off], k);
          }
        }
      TMatrixDSym R(8);
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
          const double Aij = 0.25 * (A4[i][j] + A4[j][i]);        // symmetrized, times 1/2
          const double Bij = 0.25 * (B4[i][j] - B4[j][i]);        // antisymmetrized, times 1/2
          R(i, j) = Aij; R(i + 4, j + 4) = Aij;
          R(i + 4, j) = Bij; R(j, i + 4) = Bij;
        }
      TMatrixDSymEigen eig(R);
      const auto &U = eig.GetEigenVectors();
      const auto &w = eig.GetEigenValues();
      const double norm = std::sqrt(fs * kSynth / 2.0);       // X = sqrt(fs N / 2) z,  z ~ CN(0, M)
      for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) cohFactor[a][k * 64 + i * 8 + j] = U(i, j) * std::sqrt(std::max(w(j), 0.0)) * norm;
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
void TPCNoiseSimulator::fft(std::vector<std::complex<double> > &a, bool inverse) {
  const int n = a.size();
  for (int i = 1, j = 0; i < n; ++i) {
    int bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) std::swap(a[i], a[j]);
  }
  for (int len = 2; len <= n; len <<= 1) {
    const double ang = 2 * M_PI / len * (inverse ? 1 : -1);
    const std::complex<double> wl(std::cos(ang), std::sin(ang));
    for (int i = 0; i < n; i += len) {
      std::complex<double> w(1);
      for (int j = 0; j < len / 2; ++j) {
        const auto u = a[i + j], v = a[i + j + len / 2] * w;
        a[i + j] = u + v;
        a[i + j + len / 2] = u - v;
        w *= wl;
      }
    }
  }
  if (inverse)
    for (auto &x : a) x /= n;
}

////////////////////////////////////////////////////////////////////////////////
// Spectral models (A, B): stationary noise in the "raw - FPN" domain, then the event pedestal of TPCReco.
void TPCNoiseSimulator::generateSpectral(std::vector<double> &noise) {
  const int nK = kSynth / 2 + 1;
  std::vector<std::complex<double> > coh(4 * nK), X(kSynth);
  for (int a = 0; a < nAsad; ++a) {
    std::fill(coh.begin(), coh.end(), std::complex<double>(0, 0));
    if (enableFPN) {
      for (int k = 1; k < nK - 1; ++k) {
        double xi[8], z[8];
        for (int i = 0; i < 8; ++i) xi[i] = rng->Gaus();
        const double *F = &cohFactor[a][k * 64];
        for (int i = 0; i < 8; ++i) {
          z[i] = 0;
          for (int j = 0; j < 8; ++j) z[i] += F[i * 8 + j] * xi[j];
        }
        for (int g = 0; g < 4; ++g) coh[g * nK + k] = std::complex<double>(z[g], z[g + 4]);
      }
    }
    for (int g = 0; g < 4; ++g) {
      for (int c = 0; c < 64; ++c) {
        const int ch = channelIndex(a, g, c);
        if (!strips[ch]) continue;
        std::fill(X.begin(), X.end(), std::complex<double>(0, 0));
        for (int k = 1; k < nK - 1; ++k) {
          std::complex<double> v = coh[g * nK + k];
          if (enableThermal) v += intrinsicAmp[ch][k] * std::complex<double>(rng->Gaus(), rng->Gaus());
          X[k] = v;
          X[kSynth - k] = std::conj(v);
        }
        fft(X, true);
        double ped = 0;
        for (int t = minPedCell; t <= maxPedCell; ++t) ped += X[t].real();
        ped /= (maxPedCell - minPedCell + 1);
        double *out = &noise[(size_t)ch * kCells];
        for (int t = minSigCell; t <= maxSigCell; ++t) out[t] = noiseScale * (X[t].real() - ped);
      }
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
// Overlay model (C): real noise blocks of the data (already pedestal subtracted).
void TPCNoiseSimulator::generateOverlay(std::vector<double> &noise) {
  auto randomEvent = [&]() { return libraryEvents[(size_t)(rng->Rndm() * libraryEvents.size()) % libraryEvents.size()]; };
  int eventChoice = (overlayMode == OverlayMode::event) ? randomEvent() : -1;
  std::vector<double> common(libCells);
  for (int a = 0; a < nAsad; ++a) {
    if (overlayMode == OverlayMode::asad) eventChoice = randomEvent();
    for (int g = 0; g < 4; ++g) {
      const int pos = a * 4 + g;
      int bi = -1;
      if (eventChoice >= 0) {
        auto it = blocksByEvent.find(eventChoice);
        if (it != blocksByEvent.end()) {
          auto jt = it->second.find(pos);
          if (jt != it->second.end()) bi = jt->second;
        }
      }
      if (bi < 0) {
        const auto &list = blocksByPosition[pos];
        bi = list[(size_t)(rng->Rndm() * list.size()) % list.size()];
      }
      const auto &blk = library[bi].v;
      // coherent part = mean of the connected channels of the block (for the component switches)
      std::fill(common.begin(), common.end(), 0.0);
      int ncon = 0;
      for (int c = 0; c < 64; ++c) {
        if (!strips[channelIndex(a, g, c)]) continue;
        ++ncon;
        for (int t = 0; t < libCells; ++t) common[t] += blk[c * libCells + t];
      }
      if (ncon) for (auto &x : common) x /= ncon;
      for (int c = 0; c < 64; ++c) {
        const int ch = channelIndex(a, g, c);
        if (!strips[ch]) continue;
        double *out = &noise[(size_t)ch * kCells];
        for (int t = profMinSigCell; t <= profMaxSigCell; ++t) {
          const int lt = t - profMinSigCell;
          const double total = blk[c * libCells + lt];
          double v = 0;
          if (enableThermal && enableFPN) v = total;
          else if (enableThermal) v = total - common[lt];
          else if (enableFPN) v = common[lt];
          out[t] = noiseScale * v;
        }
        // event pedestal of the configured window (exact also for a library made with another window:
        // v - mean(v[ped]) = y - mean(y[ped]))
        double ped = 0;
        for (int t = minPedCell; t <= maxPedCell; ++t) ped += out[t];
        ped /= (maxPedCell - minPedCell + 1);
        for (int t = profMinSigCell; t <= profMaxSigCell; ++t) out[t] -= ped;
      }
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
// Plane gains and the loss of charge in a channel that collects much charge (EnableStripSaturation).
void TPCNoiseSimulator::applyStripSaturation(std::vector<double> &signal, const std::vector<int> &active) const {
  auto kept = [this](double q) {   // charge after the loss, q = charge collected by the channel
    return q > 0 ? q * std::pow(1.0 + std::pow(q / stripSaturationCharge, stripSaturationPower), -1.0 / stripSaturationPower) : q;
  };
  for (int ch : active) {
    double *s = &signal[(size_t)ch * kCells];
    const int dir = strips[ch]->Dir();
    const double gain = (dir >= 0 && dir < 3) ? planeGain[dir] : 1.0;
    if (gain != 1.0)
      for (int t = 0; t < kCells; ++t) s[t] *= gain;
    if (!enableStripSaturation) continue;
    if (stripSaturationCumulative) {
      double collected = 0, before = 0;
      for (int t = 0; t < kCells; ++t) {
        collected += s[t];
        const double after = kept(collected);
        s[t] = after - before;
        before = after;
      }
    } else {
      double total = 0;
      for (int t = 0; t < kCells; ++t) total += s[t];
      if (total <= 0) continue;
      const double factor = kept(total) / total;
      for (int t = 0; t < kCells; ++t) s[t] *= factor;
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
// out[j] += crosstalkScale * (alpha_cross A_cross + alpha_chip A_chip + alpha_rest A_rest
//                              + beta_cross dA_cross/dt + beta_chip dA_chip/dt)
void TPCNoiseSimulator::addCrosstalk(const std::vector<double> &signal, const std::vector<int> &active,
                                     std::vector<double> &out) const {
  std::vector<double> Acr((size_t)nChan * kCells, 0.0), Ach((size_t)nChan * kCells, 0.0), Stot(kCells, 0.0);
  for (int k : active) {
    const double *s = &signal[(size_t)k * kCells];
    for (int t = 0; t < kCells; ++t) Stot[t] += s[t];
    for (int j : crossList[k]) {
      double *a = &Acr[(size_t)j * kCells];
      for (int t = 0; t < kCells; ++t) a[t] += s[t];
    }
    const int first = (k / 64) * 64;
    for (int j = first; j < first + 64; ++j) {
      if (j == k || !strips[j] || crossFlag[(size_t)j * nChan + k]) continue;
      double *a = &Ach[(size_t)j * kCells];
      for (int t = 0; t < kCells; ++t) a[t] += s[t];
    }
  }
  auto grad = [](const double *x, int t) {
    if (t == 0) return x[1] - x[0];
    if (t == kCells - 1) return x[kCells - 1] - x[kCells - 2];
    return 0.5 * (x[t + 1] - x[t - 1]);
  };
  for (int j = 0; j < nChan; ++j) {
    if (!strips[j]) continue;
    const double *ac = &Acr[(size_t)j * kCells], *ah = &Ach[(size_t)j * kCells], *sj = &signal[(size_t)j * kCells];
    double *o = &out[(size_t)j * kCells];
    for (int t = 0; t < kCells; ++t) {
      const double ar = Stot[t] - ac[t] - ah[t] - sj[t];
      o[t] += crosstalkScale * (alphaCross * ac[t] + alphaChip * ah[t] + alphaRest * ar + betaCross * grad(ac, t) +
                                betaChip * grad(ah, t));
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
fwk::VModule::EResultFlag TPCNoiseSimulator::Process(ModuleExchangeSpace &event) {
  auto &pev = event.tpcPEvt;
  // 1. noiseless signal of the digitizer, per channel
  std::vector<double> signal((size_t)nChan * kCells, 0.0);
  std::vector<char> isActive(nChan, 0);
  for (const auto &it : pev.GetChargeMap()) {
    const int cell = std::get<3>(it.first);
    if (cell < 0 || cell >= kCells) continue;
    auto jt = chanByStrip.find(std::make_tuple(std::get<0>(it.first), std::get<1>(it.first), std::get<2>(it.first)));
    if (jt == chanByStrip.end()) continue;
    signal[(size_t)jt->second * kCells + cell] += it.second;
    if (it.second != 0) isActive[jt->second] = 1;
  }
  std::vector<int> active;
  for (int ch = 0; ch < nChan; ++ch)
    if (isActive[ch]) active.push_back(ch);
  applyStripSaturation(signal, active);
  // 2. noise (processed domain, signal cells)
  std::vector<double> noise((size_t)nChan * kCells, 0.0);
  if (enableThermal || enableFPN) {
    if (model == Model::overlay) generateOverlay(noise);
    else generateSpectral(noise);
  }
  // 3. signal + crosstalk
  std::vector<double> add(signal);
  if (enableCrosstalk && !active.empty()) addCrosstalk(signal, active, add);
  // 4. event pedestal of the signal part, saturation, new charge map
  pev.Clear();
  for (int ch = 0; ch < nChan; ++ch) {
    if (!strips[ch]) continue;
    const double *ad = &add[(size_t)ch * kCells];
    double ped = 0;
    for (int t = minPedCell; t <= maxPedCell; ++t) ped += ad[t];
    ped /= (maxPedCell - minPedCell + 1);
    const double sat = 4095.0 - pedRaw[ch];
    const double *nz = &noise[(size_t)ch * kCells];
    for (int t = minSigCell; t <= maxSigCell; ++t) {
      double v = nz[t] + ad[t] - ped;
      if (enableSaturation) v = std::min(v, sat);
      if (quantization > 0) v = quantization * std::round(v / quantization);
      pev.AddValByStrip(strips[ch], t, v);
    }
  }
  ++nEvents;
  return fwk::VModule::eSuccess;
}

////////////////////////////////////////////////////////////////////////////////
fwk::VModule::EResultFlag TPCNoiseSimulator::Finish() {
  std::cout << "TPCNoiseSimulator: " << nEvents << " events" << std::endl;
  return fwk::VModule::eSuccess;
}
