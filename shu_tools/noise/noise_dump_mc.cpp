// noise_dump_mc.cpp - PEventTPC of Monte Carlo files (or of any TPCData file with an "Event" branch)
// converted to the channel layout of noise_dump_graw, for noise_benchmark.py / noise_validate.py.
//
// Output ROOT file:
//   TTree "mcframes": event (entry number), eventId, v[asad*4*64*512] (float, 0 where the map has
//                     no entry), nfilled (number of map entries)
//   TTree "channels": same channel map as noise_dump_graw (FPN channels included, flagged)
//   TParameter samplingRate / driftVelocity / stripPitch, TNamed geometryFile
//
// Usage: noise_dump_mc --geometry GEOMETRY.dat --output out.root [--max-events N] [--first N] mc1.root [mc2.root ...]

#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include "TPCReco/GeometryTPC.h"
#include "TPCReco/PEventTPC.h"

int main(int argc, char **argv) {
  std::string geometryFile, outputFile;
  long maxEvents = -1, firstEvent = 0;
  std::vector<std::string> inputs;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--geometry" && i + 1 < argc) geometryFile = argv[++i];
    else if (a == "--output" && i + 1 < argc) outputFile = argv[++i];
    else if (a == "--max-events" && i + 1 < argc) maxEvents = std::stol(argv[++i]);
    else if (a == "--first" && i + 1 < argc) firstEvent = std::stol(argv[++i]);
    else if (!a.empty() && a[0] == '-') { std::cerr << "Unknown option " << a << "\n"; return 1; }
    else inputs.push_back(a);
  }
  if (geometryFile.empty() || outputFile.empty() || inputs.empty()) {
    std::cerr << "Usage: " << argv[0] << " --geometry GEOMETRY.dat --output out.root [--max-events N] [--first N] mc.root ...\n";
    return 1;
  }
  auto geometry = std::make_shared<GeometryTPC>(geometryFile.c_str(), false);
  if (!geometry->IsOK()) { std::cerr << "Cannot load geometry\n"; return 1; }
  int nAsad = 0;
  for (int c = 0; c < geometry->GetCoboNboards(); ++c) nAsad += geometry->GetAsadNboards(c);
  const int nChan = nAsad * 4 * 64, nCell = 512;

  TFile out(outputFile.c_str(), "RECREATE");
  out.SetCompressionSettings(505);
  TTree tOut("mcframes", "PEventTPC in the channel layout [asad][aget][channel][cell]");
  Long64_t bEntry = 0;
  UInt_t bEventId = 0;
  Int_t bFilled = 0;
  std::vector<float> v(nChan * nCell);
  tOut.Branch("event", &bEntry, "event/L");
  tOut.Branch("eventId", &bEventId, "eventId/i");
  tOut.Branch("nfilled", &bFilled, "nfilled/I");
  tOut.Branch("v", v.data(), Form("v[%d]/F", nChan * nCell));

  long nDone = 0, nSeen = 0, nUnmapped = 0;
  for (const auto &path : inputs) {
    TFile in(path.c_str(), "READ");
    if (in.IsZombie()) { std::cerr << "Cannot open " << path << "\n"; return 1; }
    auto *tree = dynamic_cast<TTree *>(in.Get("TPCData"));
    if (!tree || !tree->GetBranch("Event")) { std::cerr << "No TPCData/Event in " << path << "\n"; return 1; }
    PEventTPC *pev = nullptr;
    // the sub-branches of the split "Event" object have no "Event." prefix: read everything
    tree->SetBranchAddress("Event", &pev);
    for (Long64_t i = 0; i < tree->GetEntries(); ++i, ++nSeen) {
      if (nSeen < firstEvent) continue;
      if (maxEvents >= 0 && nDone >= maxEvents) break;
      tree->GetEntry(i);
      std::fill(v.begin(), v.end(), 0.0f);
      bFilled = 0;
      for (const auto &it : pev->GetChargeMap()) {
        int dir = std::get<0>(it.first), sec = std::get<1>(it.first), num = std::get<2>(it.first), cell = std::get<3>(it.first);
        auto s = geometry->GetStripByDir(dir, sec, num);
        if (!s || cell < 0 || cell >= nCell) { ++nUnmapped; continue; }
        int idx = ((s->AsadId() * 4 + s->AgetId()) * 64 + s->AgetCh()) * nCell + cell;
        v[idx] += it.second;
        ++bFilled;
      }
      bEntry = nDone;
      bEventId = pev->GetEventInfo().GetEventId();
      tOut.Fill();
      ++nDone;
    }
    in.Close();
    if (maxEvents >= 0 && nDone >= maxEvents) break;
  }
  out.cd();
  tOut.Write();
  // channel map (same layout as noise_dump_graw)
  TTree tChan("channels", "channel map");
  Int_t cCobo, cAsad, cAget, cRaw, cNormal, cIsFPN, cDir, cSection, cStrip, cGlobal, cNpads;
  Double_t cLength, cX0, cY0, cX1, cY1;
  tChan.Branch("cobo", &cCobo, "cobo/I"); tChan.Branch("asad", &cAsad, "asad/I"); tChan.Branch("aget", &cAget, "aget/I");
  tChan.Branch("rawch", &cRaw, "rawch/I"); tChan.Branch("normch", &cNormal, "normch/I"); tChan.Branch("isFPN", &cIsFPN, "isFPN/I");
  tChan.Branch("dir", &cDir, "dir/I"); tChan.Branch("section", &cSection, "section/I"); tChan.Branch("strip", &cStrip, "strip/I");
  tChan.Branch("globalch", &cGlobal, "globalch/I"); tChan.Branch("npads", &cNpads, "npads/I"); tChan.Branch("length", &cLength, "length/D");
  tChan.Branch("x0", &cX0, "x0/D"); tChan.Branch("y0", &cY0, "y0/D"); tChan.Branch("x1", &cX1, "x1/D"); tChan.Branch("y1", &cY1, "y1/D");
  std::set<int> fpnRaw;
  for (int i = 0; i < geometry->GetAgetNchannels_fpn(); ++i) fpnRaw.insert(geometry->Aget_fpn2raw(i));
  std::map<int, int> raw2normal;
  for (int n = 0; n < geometry->GetAgetNchannels(); ++n) raw2normal[geometry->Aget_normal2raw(n)] = n;
  for (int cobo = 0; cobo < geometry->GetCoboNboards(); ++cobo)
    for (int asad = 0; asad < geometry->GetAsadNboards(cobo); ++asad)
      for (int aget = 0; aget < geometry->GetAgetNchips(); ++aget)
        for (int raw = 0; raw < 68; ++raw) {
          cCobo = cobo; cAsad = asad; cAget = aget; cRaw = raw;
          cIsFPN = fpnRaw.count(raw) ? 1 : 0;
          cNormal = cIsFPN ? -1 : raw2normal.at(raw);
          cDir = cSection = cStrip = cGlobal = -1; cNpads = 0; cLength = cX0 = cY0 = cX1 = cY1 = 0;
          if (!cIsFPN) {
            auto s = geometry->GetStripByAget(cobo, asad, aget, cNormal);
            if (s) {
              cDir = s->Dir(); cSection = s->Section(); cStrip = s->Num(); cGlobal = s->GlobalCh(); cNpads = s->Npads();
              cLength = s->Length(); cX0 = s->Start().X(); cY0 = s->Start().Y(); cX1 = s->End().X(); cY1 = s->End().Y();
            }
          }
          tChan.Fill();
        }
  tChan.Write();
  TNamed("geometryFile", geometryFile.c_str()).Write();
  TParameter<double>("samplingRate", geometry->GetSamplingRate()).Write();
  TParameter<double>("driftVelocity", geometry->GetDriftVelocity()).Write();
  TParameter<double>("stripPitch", geometry->GetStripPitch()).Write();
  out.Close();
  std::cout << "Events written: " << nDone << ", map entries without strip / outside 0-511: " << nUnmapped
            << "\nOutput: " << outputFile << std::endl;
  return 0;
}
