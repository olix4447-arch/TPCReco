#!/usr/bin/env python3
"""Candidates for the two lines of cluster charge vs total length, produced by the beam (same vertex distribution, detector, gas and noise as make_configs.py), only the full variant.
N14res     14N(g,p)13C through the 14N state 8.062 MeV (width 0.030 MeV) folded with the beam spectrum      N14flat   the same reaction, only the beam spectrum
C12rec, N15rec, O16rec   single nuclei, kinetic energy flat 0.4-5 MeV, isotropic: the spectrum is NOT physical, the samples show where the nuclei lie, not how many there are
The generator does not know 14N: 16O(g,p)15N is used with the photon energy shifted by the difference of the thresholds. The energy in the centre of mass is exact; the proton gets 15/16 of it instead of 13/14 (+1 %).
Usage (through run_mc.sh): MAKE_CONFIGS=.../make_configs_beam.py NSIG=2.6 ./run_mc.sh -k "N14res C12rec" -v full ...      Arguments as make_configs.py"""
import copy, json, os, runpy, sys
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_configs.py"), run_name="__main__")
P = json.load(open(os.path.join(sys.argv[1], "parameters.json"))); base = json.load(open(os.path.join(sys.argv[1], "mc_E826_O16_full.json"))); u = lambda k, **p: {"distribution": k, "parameters": p}
U = 931.49410; M = dict(p=1.00782503190, C13=13.00335483534, N14=14.00307400443, N15=15.0001088983, O16=15.99491461957)
thr = lambda t, h: (M["p"] + M[h] - M[t]) * U; SHIFT = thr("O16", "N15") - thr("N14", "C13")
def save(kind, change):
    c = copy.deepcopy(base); g = c["ModuleConfiguration"]["Generator"]["EventGenerator"]; change(g, g["Reactions"][0]); json.dump(c, open(os.path.join(sys.argv[1], "mc_E826_%s_full.json" % kind), "w"), indent=2)
def n14(spectrum):
    def f(g, r): r.update(tag="N15_PROTON", target="OXYGEN_16", FirstProduct="PROTON", SecondProduct="NITROGEN_15"); g["Beam"]["GammaEnergy"] = spectrum
    return f
save("N14res", n14(u("EProviderGausBW", meanE=P["energy"] + SHIFT, sigmaE=P["sigmaE"], resonanceE=8.062 + SHIFT, resonanceWidth=0.030)))
save("N14flat", n14(u("EProviderGaus", meanE=P["energy"] + SHIFT, sigmaE=P["sigmaE"])))
def nucleus(pid):
    def f(g, r):
        g["Beam"]["GammaEnergy"] = u("EProviderSingle", singleE=0)
        g["Reactions"] = [{"type": "ParticleGun", "branchingRatio": 1, "tag": "PARTICLE_GUN", "Particle": pid, "Theta": r["Theta"], "Phi": r["Phi"], "KineticEnergy": u("EProviderUniform", minE=0.4, maxE=5.0)}]
    return f
for k, pid in (("C12rec", "CARBON_12"), ("N15rec", "NITROGEN_15"), ("O16rec", "OXYGEN_16")): save(k, nucleus(pid))
