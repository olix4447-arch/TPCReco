#!/usr/bin/env python3
"""Single alpha particles (background) with exactly the detector, gas and noise settings of make_configs.py: kind "alpha", only the full variant.
Kinetic energy flat 0.3-3.5 MeV (tracks of about 10-130 mm at 110 mbar), isotropic, start points uniform in the gas volume. The energy spectrum is NOT the one of the real background: the sample shows where alphas lie, not how many there are.
Usage (through run_mc.sh): MAKE_CONFIGS=.../make_configs_alpha.py NSIG=2.6 ./run_mc.sh -k alpha -v full ...      Arguments as make_configs.py"""
import json, os, runpy, sys
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_configs.py"), run_name="__main__")
c = json.load(open(os.path.join(sys.argv[1], "mc_E826_O16_full.json"))); g = c["ModuleConfiguration"]["Generator"]["EventGenerator"]; u = lambda k, **p: {"distribution": k, "parameters": p}
g["Beam"]["BeamGeometry"]["BeamPosition"] = {"x": 0, "y": 0, "z": 0}; g["Beam"]["GammaEnergy"] = u("EProviderSingle", singleE=0)
g["Vertex"] = {"VertexTransverse": u("XYProviderGaussTail", meanX=0.0, meanY=0.0, flatR=95.0, sigma=1.0), "VertexLongitudinal": u("ZProviderUniform", minZ=-165.0, maxZ=165.0)}
g["Reactions"] = [{"type": "ParticleGun", "branchingRatio": 1, "tag": "PARTICLE_GUN", "Particle": "ALPHA", "Theta": u("AngleProviderCosIso", minCos=-1.0, maxCos=1.0), "Phi": u("AngleProviderPhi", polDegree=0, polAngle=0), "KineticEnergy": u("EProviderUniform", minE=0.3, maxE=3.5)}]
json.dump(c, open(os.path.join(sys.argv[1], "mc_E826_alpha_full.json"), "w"), indent=2)
