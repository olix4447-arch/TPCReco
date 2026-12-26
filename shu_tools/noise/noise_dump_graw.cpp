// noise_dump_graw.cpp - dump of raw GET frames for the noise / crosstalk analysis
//
// Reads GRAW files (any number, one or more per AsAd) with the TPCReco GRAW reader and writes, per
// frame (= one event of one AsAd), all 4 AGET x 68 channels (FPN channels included) x 512 cells of
// raw ADC values together with the header data needed by the noise analysis (eventIdx, eventTime,
// CoBo/AsAd, lastCell of every AGET). No pedestal or FPN correction is applied here: the
// TPCReco processing is redone in noise_extract.py, where the raw data are needed anyway (FPN
// channels, SCA pattern).
//
// Output ROOT file:
//   TTree "frames"   - one entry per frame
//   TTree "channels" - channel map: (cobo, asad, aget, raw channel) -> strip (dir, section, number,
//                      length, pads, end points); FPN channels and unconnected inputs flagged
//   TTree "tpcreco"  - optional (--check N): the PEventTPC charge map that TPCReco itself makes
//                      (EventSourceMultiGRAW, default pedestal settings) for the first N events,
//                      used by noise_extract.py --verify to prove that the Python processing is
//                      identical to TPCReco
//   TNamed / TParameter objects with the geometry file and run conditions
//
// Usage:
//   noise_dump_graw --geometry GEOMETRY.dat --output dump.root [--first N] [--max-events N]
//                   [--every K] [--check N] file1.graw [file2.graw ...]
//
// Events are selected by eventIdx: the sorted list of eventIdx values found in all files is
// taken from position --first, every K-th event, at most --max-events events.

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <boost/property_tree/ptree.hpp>

#include "TPCReco/EventSourceMultiGRAW.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/GrawFile.h"
#include "TPCReco/PEventTPC.h"

namespace {

constexpr int kAgets = graw::kAgetsPerAsad;          // 4
constexpr int kChans = graw::kChannelsPerAget;        // 68
constexpr int kCells = graw::kCellsPerChannel;        // 512
constexpr int kSamples = kAgets * kChans * kCells;    // 139264

void usage(const char *prog) {
  std::cerr << "Usage: " << prog
            << " --geometry GEOMETRY.dat --output dump.root [--first N] [--max-events N] [--every K]"
               " [--check N] file1.graw [file2.graw ...]\n";
}

} // namespace

int main(int argc, char **argv) {
  std::string geometryFile, outputFile;
  long firstEvent = 0, maxEvents = -1, every = 1, nCheck = 0;
  std::vector<std::string> inputFiles;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&](const char *name) -> std::string {
      if (i + 1 >= argc) {
        std::cerr << "Missing value of " << name << "\n";
        std::exit(1);
      }
      return argv[++i];
    };
    if (a == "--geometry") geometryFile = next("--geometry");
    else if (a == "--output") outputFile = next("--output");
    else if (a == "--first") firstEvent = std::stol(next("--first"));
    else if (a == "--max-events") maxEvents = std::stol(next("--max-events"));
    else if (a == "--every") every = std::max(1L, std::stol(next("--every")));
    else if (a == "--check") nCheck = std::stol(next("--check"));
    else if (a == "-h" || a == "--help") { usage(argv[0]); return 0; }
    else if (!a.empty() && a[0] == '-') { std::cerr << "Unknown option " << a << "\n"; usage(argv[0]); return 1; }
    else inputFiles.push_back(a);
  }
  if (geometryFile.empty() || outputFile.empty() || inputFiles.empty()) { usage(argv[0]); return 1; }

  auto geometry = std::make_shared<GeometryTPC>(geometryFile.c_str(), false);
  if (!geometry->IsOK()) { std::cerr << "Cannot load geometry " << geometryFile << "\n"; return 1; }

  // ---- 1. headers of all files: eventIdx -> list of (file, frame) --------------------------------
  std::vector<std::unique_ptr<graw::GrawFile>> files;
  std::map<uint32_t, std::vector<std::pair<int, std::size_t>>> framesByEvent;
  for (std::size_t f = 0; f < inputFiles.size(); ++f) {
    auto gf = std::make_unique<graw::GrawFile>();
    if (!gf->open(inputFiles[f])) { std::cerr << "Cannot open " << inputFiles[f] << "\n"; return 1; }
    graw::FrameHeader h;
    std::size_t n = gf->nFrames();
    for (std::size_t i = 0; i < n; ++i) {
      if (!gf->readHeader(i, h)) { std::cerr << "Bad header: " << inputFiles[f] << " frame " << i << "\n"; continue; }
      if (!h.isCoBoData()) continue;
      framesByEvent[h.eventIdx].push_back({(int)f, i});
    }
    std::cout << "File " << inputFiles[f] << ": " << n << " frames\n";
    files.push_back(std::move(gf));
  }
  std::vector<uint32_t> events;
  {
    long pos = 0;
    for (const auto &e : framesByEvent) {
      if (pos >= firstEvent && (pos - firstEvent) % every == 0) events.push_back(e.first);
      ++pos;
      if (maxEvents >= 0 && (long)events.size() >= maxEvents) break;
    }
  }
  std::cout << "Events found: " << framesByEvent.size() << ", selected: " << events.size() << "\n";

  // ---- 2. output ------------------------------------------------------------------------------------
  TFile out(outputFile.c_str(), "RECREATE");
  if (out.IsZombie()) { std::cerr << "Cannot create " << outputFile << "\n"; return 1; }
  out.SetCompressionSettings(505);  // ZSTD level 5

  TTree tFrames("frames", "raw GET frames (4 AGET x 68 channels x 512 cells)");
  UInt_t bEvent = 0;
  ULong64_t bTime = 0;
  Int_t bCobo = 0, bAsad = 0;
  UShort_t bFrameType = 0, bRevision = 0, bReadOffset = 0;
  UShort_t bLastCell[kAgets];
  UShort_t bMult[kAgets];
  UShort_t bNsamp[kAgets * kChans];
  static UShort_t bRaw[kSamples];
  tFrames.Branch("event", &bEvent, "event/i");
  tFrames.Branch("time", &bTime, "time/l");
  tFrames.Branch("cobo", &bCobo, "cobo/I");
  tFrames.Branch("asad", &bAsad, "asad/I");
  tFrames.Branch("frameType", &bFrameType, "frameType/s");
  tFrames.Branch("revision", &bRevision, "revision/s");
  tFrames.Branch("readOffset", &bReadOffset, "readOffset/s");
  tFrames.Branch("lastCell", bLastCell, "lastCell[4]/s");
  tFrames.Branch("multiplicity", bMult, "multiplicity[4]/s");
  tFrames.Branch("nsamp", bNsamp, "nsamp[272]/s");
  tFrames.Branch("raw", bRaw, "raw[139264]/s");  // index = (aget*68 + rawChannel)*512 + cell

  graw::Frame frame;
  long nWritten = 0, nPartial = 0;
  for (auto ev : events) {
    for (const auto &fr : framesByEvent[ev]) {
      if (!files[fr.first]->readFrame(fr.second, frame)) {
        std::cerr << "Cannot read frame " << fr.second << " of " << inputFiles[fr.first] << "\n";
        continue;
      }
      const auto &h = frame.header;
      bEvent = h.eventIdx;
      bTime = h.eventTime;
      bCobo = h.coboIdx;
      bAsad = h.asadIdx;
      bFrameType = h.frameType;
      bRevision = h.revision;
      bReadOffset = h.readOffset;
      bool partial = false;
      for (int a = 0; a < kAgets; ++a) {
        bLastCell[a] = h.lastCell[a];
        bMult[a] = h.multiplicity[a];
        for (int c = 0; c < kChans; ++c) {
          bNsamp[a * kChans + c] = frame.nSamples(a, c);
          if (frame.nSamples(a, c) != kCells) partial = true;
        }
      }
      const uint16_t *d = frame.data();
      for (int i = 0; i < kSamples; ++i) bRaw[i] = d[i];
      if (partial) {  // missing samples are written as 0 (nsamp tells which channels are complete)
        for (int a = 0; a < kAgets; ++a)
          for (int c = 0; c < kChans; ++c)
            for (int k = 0; k < kCells; ++k)
              if (!frame.hasSample(a, c, k)) bRaw[(a * kChans + c) * kCells + k] = 0;
        ++nPartial;
      }
      tFrames.Fill();
      ++nWritten;
    }
  }
  std::cout << "Frames written: " << nWritten << " (incomplete channels in " << nPartial << " frames)\n";

  // ---- 3. channel map ----------------------------------------------------------------------------------
  TTree tChan("channels", "channel map");
  Int_t cCobo, cAsad, cAget, cRaw, cNormal, cIsFPN, cDir, cSection, cStrip, cGlobal, cNpads;
  Double_t cLength, cX0, cY0, cX1, cY1;
  tChan.Branch("cobo", &cCobo, "cobo/I");
  tChan.Branch("asad", &cAsad, "asad/I");
  tChan.Branch("aget", &cAget, "aget/I");
  tChan.Branch("rawch", &cRaw, "rawch/I");        // 0-67
  tChan.Branch("normch", &cNormal, "normch/I");    // 0-63, -1 for FPN
  tChan.Branch("isFPN", &cIsFPN, "isFPN/I");
  tChan.Branch("dir", &cDir, "dir/I");             // 0=U 1=V 2=W, -1 = FPN or not connected
  tChan.Branch("section", &cSection, "section/I");
  tChan.Branch("strip", &cStrip, "strip/I");
  tChan.Branch("globalch", &cGlobal, "globalch/I");
  tChan.Branch("npads", &cNpads, "npads/I");
  tChan.Branch("length", &cLength, "length/D");    // [mm]
  tChan.Branch("x0", &cX0, "x0/D");                // strip start [mm]
  tChan.Branch("y0", &cY0, "y0/D");
  tChan.Branch("x1", &cX1, "x1/D");                // strip end [mm]
  tChan.Branch("y1", &cY1, "y1/D");
  std::set<int> fpnRaw;
  for (int i = 0; i < geometry->GetAgetNchannels_fpn(); ++i) fpnRaw.insert(geometry->Aget_fpn2raw(i));
  std::map<int, int> raw2normal;
  for (int n = 0; n < geometry->GetAgetNchannels(); ++n) raw2normal[geometry->Aget_normal2raw(n)] = n;
  for (int cobo = 0; cobo < geometry->GetCoboNboards(); ++cobo) {
    for (int asad = 0; asad < geometry->GetAsadNboards(cobo); ++asad) {
      for (int aget = 0; aget < geometry->GetAgetNchips(); ++aget) {
        for (int raw = 0; raw < kChans; ++raw) {
          cCobo = cobo; cAsad = asad; cAget = aget; cRaw = raw;
          cIsFPN = fpnRaw.count(raw) ? 1 : 0;
          cNormal = cIsFPN ? -1 : raw2normal.at(raw);
          cDir = -1; cSection = -1; cStrip = -1; cGlobal = -1; cNpads = 0;
          cLength = 0; cX0 = cY0 = cX1 = cY1 = 0;
          if (!cIsFPN) {
            auto s = geometry->GetStripByAget(cobo, asad, aget, cNormal);
            if (s) {
              cDir = s->Dir(); cSection = s->Section(); cStrip = s->Num(); cGlobal = s->GlobalCh();
              cNpads = s->Npads(); cLength = s->Length();
              cX0 = s->Start().X(); cY0 = s->Start().Y(); cX1 = s->End().X(); cY1 = s->End().Y();
            }
          }
          tChan.Fill();
        }
      }
    }
  }

  // ---- 4. optional: TPCReco processing of the same events (reference for --verify) --------------
  if (nCheck > 0 && !events.empty()) {
    TTree tReco("tpcreco", "PEventTPC charge map made by TPCReco (EventSourceMultiGRAW)");
    UInt_t rEvent = 0;
    std::vector<int> rDir, rSec, rStrip, rCell;
    std::vector<double> rVal;
    tReco.Branch("event", &rEvent, "event/i");
    tReco.Branch("dir", &rDir);
    tReco.Branch("section", &rSec);
    tReco.Branch("strip", &rStrip);
    tReco.Branch("cell", &rCell);
    tReco.Branch("val", &rVal);
    EventSourceMultiGRAW source(geometryFile);
    boost::property_tree::ptree ped;
    ped.put("remove", true);
    ped.put("minPedestalCell", 5);
    ped.put("maxPedestalCell", 25);
    ped.put("minSignalCell", 5);
    ped.put("maxSignalCell", 506);
    source.configurePedestal(ped);
    std::ostringstream list;
    for (std::size_t f = 0; f < inputFiles.size(); ++f) list << (f ? "," : "") << inputFiles[f];
    source.loadDataFile(list.str());
    // entries of the first stream in file order; the event number is taken from the PEventTPC
    for (long k = 0; k < std::min<long>(nCheck, (long)source.numberOfEvents()); ++k) {
      source.loadFileEntry(k);
      auto pev = source.getCurrentPEvent();
      rEvent = pev->GetEventInfo().GetEventId();
      rDir.clear(); rSec.clear(); rStrip.clear(); rCell.clear(); rVal.clear();
      for (const auto &it : pev->GetChargeMap()) {
        rDir.push_back(std::get<0>(it.first));
        rSec.push_back(std::get<1>(it.first));
        rStrip.push_back(std::get<2>(it.first));
        rCell.push_back(std::get<3>(it.first));
        rVal.push_back(it.second);
      }
      tReco.Fill();
    }
    out.cd();
    tReco.Write();
    std::cout << "TPCReco reference events written: " << tReco.GetEntries() << "\n";
  }

  out.cd();
  tFrames.Write();
  tChan.Write();
  TNamed("geometryFile", geometryFile.c_str()).Write();
  TParameter<double>("samplingRate", geometry->GetSamplingRate()).Write();   // [MHz]
  TParameter<double>("driftVelocity", geometry->GetDriftVelocity()).Write(); // [cm/us]
  TParameter<double>("stripPitch", geometry->GetStripPitch()).Write();       // [mm]
  TParameter<int>("fpnRaw0", geometry->Aget_fpn2raw(0)).Write();
  out.Close();
  std::cout << "Output: " << outputFile << "\n";
  return 0;
}
