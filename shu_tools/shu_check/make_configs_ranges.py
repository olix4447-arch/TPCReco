#!/usr/bin/env python3
"""As make_configs.py of e826; with RANGES=SRIM the full simulation uses ToyIonizationSimulator (SRIM range and dE/dx tables of TPCReco) in place of Geant4; everything after the ionisation is the same. Called by run_mc.sh (MAKE_CONFIGS)."""
import json, os, subprocess, sys
H = "/home/jovyan/HIgS_analysis/shu_tools/mc/e826/make_configs.py"; subprocess.run([sys.executable, H] + sys.argv[1:], check=True)
if os.environ.get("RANGES") == "SRIM":
    p = json.load(open(sys.argv[1] + "/parameters.json"))
    for k in ("O16", "3prong"):
        f = "%s/mc_E826_%s_full.json" % (sys.argv[1], k); c = json.load(open(f)); c["ModuleSequence"] = ["ToyIonizationSimulator" if m == "GeantSim" else m for m in c["ModuleSequence"]]; del c["ModuleConfiguration"]["GeantSim"]
        c["ModuleConfiguration"]["ToyIonizationSimulator"] = {"Temperature": p["temperature"], "Pressure": p["pressure"], "PointsPerMm": 10.0}; json.dump(c, open(f, "w"), indent=2)
