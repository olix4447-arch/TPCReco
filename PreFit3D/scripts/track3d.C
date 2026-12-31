// track3d.C - writes the table of PreFit3D as Track3D objects of TPCReco: tree TPCRecoData with the branches RecoEvent and EventInfo, the same as tpcReco --output.recoTree
// Run by scripts/track3d.sh.  16O = segments alpha + 12C, 12C = three alphas; every segment is a straight line from the vertex to the end of the track, mm, detector frame
// Not stored in Track3D: energy, flags, bend and kink of the alpha.  Hits, charge profile and time stamp stay empty
#include <iostream>
#include <string>
#include <vector>
#include <ROOT/RDataFrame.hxx>
#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>
#include "TPCReco/EventInfo.h"
#include "TPCReco/GeometryTPC.h"
#include "TPCReco/Track3D.h"

R__LOAD_LIBRARY(libTPCDataFormats)

using Points = std::vector<TVector3>;

int track3d(const char *table, const char *output, const char *geometryFile) {
  // RDataFrame reads both formats of the table: RNTuple (new uproot) and TTree (old uproot)
  ROOT::RDataFrame events("events", table);
  if (!events.HasColumn("run") || !events.HasColumn("run_event")) {
    std::cerr << "no columns run and run_event in " << table << std::endl;
    return 1;
  }
  auto point = [](const std::string &name) {
    return "TVector3(" + name + "_x, " + name + "_y, " + name + "_z)";
  };
  auto columns = events.Define("runId_", "(Long64_t)run")
                     .Define("eventId_", "(Long64_t)run_event")
                     .Define("reaction_", "(int)reaction")
                     .Define("points_", "std::vector<TVector3>{" + point("vertex") + ", " + point("alpha_end") + ", " + point("end2") + ", " + point("end3") + "}");
  auto runs = columns.Take<Long64_t>("runId_");
  auto ids = columns.Take<Long64_t>("eventId_");
  auto reactions = columns.Take<int>("reaction_");
  auto points = columns.Take<Points>("points_");
  const std::size_t n = runs->size();

  // TrackSegment3D needs a geometry for its projections; it is not written to the file
  auto geometry = std::make_shared<GeometryTPC>(geometryFile, false);
  if (!geometry->IsOK()) {
    std::cerr << "wrong geometry file " << geometryFile << std::endl;
    return 1;
  }

  TFile out(output, "RECREATE");
  if (out.IsZombie()) return 1;
  auto *tree = new TTree("TPCRecoData", "Reconstructed events, PreFit3D");
  auto *track = new Track3D();
  auto *info = new eventraw::EventInfo();
  tree->Branch("RecoEvent", &track);
  tree->Branch("EventInfo", &info);

  int nO16 = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const bool isO16 = (*reactions)[i] == 16;
    const Points &p = (*points)[i];
    *track = Track3D();
    const int nSegments = isO16 ? 2 : 3;
    for (int k = 1; k <= nSegments; ++k) {
      TrackSegment3D segment;
      segment.setGeometry(geometry);
      segment.setStartEnd(p[0], p[k]);
      segment.setPID(isO16 && k == 2 ? pid_type::CARBON_12 : pid_type::ALPHA);
      track->addSegment(segment);
    }
    *info = eventraw::EventInfo();
    info->SetRunId((*runs)[i]);
    info->SetEventId((*ids)[i]);
    info->SetPedestalSubtracted(true);
    tree->Fill();
    nO16 += isO16;
  }
  tree->Write();
  out.Close();
  std::cout << n << " events -> " << output << " | Track3D: 16O " << nO16 << " 12C " << n - nO16 << std::endl;
  return 0;
}
