// dump_maps.cpp - raw U, V, W maps (time [mm] vs strip [mm], pedestal subtracted, no filter) of the listed events.
// The same maps as at the input of prefilter.cpp. Usage: DUMP_EVENTS="ID,ID,..." dump_maps OUTPUT.root <tpcReco options>
// Output: TH2D ev<ID>_U, ev<ID>_V, ev<ID>_W. The entry of an event in a single-run file equals its event id.
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <TFile.h>
#include <TH2D.h>
#include "TPCReco/ConfigManager.h"
#include "TPCReco/EventSourceFactory.h"
#include "TPCReco/EventTPC.h"
int main(int argc, char **argv) {
  const char *list = std::getenv("DUMP_EVENTS"); if (argc < 3 || !list) { std::cerr << "Usage: DUMP_EVENTS=ID,ID dump_maps OUTPUT.root <tpcReco options>\n"; return 1; }
  const std::string name = argv[1]; argv[1] = argv[0];
  ConfigManager cm; auto config = cm.getConfig(argc - 1, argv + 1); auto source = EventSourceFactory::makeEventSourceObject(config);
  const definitions::projection_type proj[3] = {definitions::projection_type::DIR_TIME_U, definitions::projection_type::DIR_TIME_V, definitions::projection_type::DIR_TIME_W};
  TFile out(name.c_str(), "RECREATE"); std::stringstream s(list); std::string w;
  while (std::getline(s, w, ',')) {
    source->loadFileEntry(std::stol(w)); auto event = source->getCurrentEvent(); const long id = event->GetEventInfo().GetEventId();
    if (id != std::stol(w)) std::cerr << "WARNING entry " << w << " holds event " << id << "\n";
    for (int d = 0; d < 3; ++d) { auto h = event->get2DProjection(proj[d], filter_type::none, scale_type::mm); auto c = std::unique_ptr<TH2D>((TH2D *)h->Clone(Form("ev%ld_%c", id, "UVW"[d]))); out.cd(); c->Write(); }
  }
  out.Close();
}
