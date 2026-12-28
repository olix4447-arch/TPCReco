#!/usr/bin/env python3
"""MC configurations for 8.26 MeV, 110 mbar: 2-prong, 3-prong and dots, each clean and full.

Usage: make_configs.py OUTPUT_DIR [KEY=VALUE ...]     KEY: any entry of P below
clean: straight tracks with the tabulated range and dE/dx, no drift diffusion, no noise. Only the strip response.
full : Geant4 (energy loss fluctuations, multiple scattering), drift diffusion, slow time tail, gain fluctuation,
       trigger threshold, measured noise + coherent noise + crosstalk + ADC saturation
"""
import copy, json, os, sys

HOME = "/home/jovyan/HIgS_analysis/"
P = dict(energy=8.26, sigmaE=0.165, pressure=0.1106, temperature=296.65, flatR=3.47, beamTail=1.96, beamY=-0.71, halfLength=165.0,
         scale=5.7e5, scaleFull=0.0, sigmaXY=0.5, sigmaZ=0.8, peaking=232, diffT=0.23, diffL=0.23, tail=0.065, tailTau=4230.0, gainSmear=0.04,
         threshold=0.08, triggerClean=0.12, triggerFull=0.128, dotE=0.221, dotSigma=0.028, dotParticle="CARBON_12", track3D=0,
         # narrow state of the target nucleus [MeV]: energy (0 = smooth Gaussian spectrum) and width
         resO16=0.0, resO17=0.0, resO18=0.0, res3prong=0.0, resWidth=0.005,
         # mixture of narrow states "energy:width:weight,...": run_mc.sh gives every part one state, parts are shared by weight
         # loss of charge that grows with the charge of one strip (EnableStripSaturation of TPCNoiseSimulator, build_strip_saturation):
         # stripQs [ADC summed over the time cells] 0 = off; stripPower 1: q = q0 / (1 + q0 / Qs); gains of the planes before the loss
         stripQs=0.0, stripPower=1.0, stripMode="cumulative", gainU=1.0, gainV=1.0, gainW=1.0,
         statesO17="", statesO18="", nuclearStopping=0, ionModel="default", msc="Urban", noise=HOME + "shu_output/runs_E826/20260820071526/noise/noise_profile_20260820071526_C1.root",
         geometry=HOME + "build_merge_geant/resources/geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat", response=HOME + "shu_output/mc/strip_response/")


def dist(kind, **par):
    return {"distribution": kind, "parameters": par}


ISO = lambda: dist("AngleProviderCosIso", minCos=-1.0, maxCos=1.0)
PHI = lambda: dist("AngleProviderPhi", polDegree=0, polAngle=0)


def reactions(p):
    two = lambda a, br: {"type": "TwoProng", "branchingRatio": br, "tag": "C%d_ALPHA" % (a - 4), "target": "OXYGEN_%d" % a, "FirstProduct": "ALPHA",
                         "SecondProduct": "CARBON_%d" % (a - 4), "Theta": ISO(), "Phi": PHI()}
    return {
        # 16O and 18O(gamma,alpha)12C, 14C (no range table for 13C, so no 17O); equal statistics, separable by SimEvent.reactionType
        "2prong": [two(16, 0.5), two(18, 0.5)],
        # one isotope per sample; O17 only in the full variant (Geant4), the straight tracks have no range table of 13C
        "O16": [two(16, 1)], "O17": [two(17, 1)], "O18": [two(18, 1)],
        # 12C(gamma,alpha)8Be(g.s.) -> 3 alpha; atomic mass of 8Be
        "3prong": [{"type": "ThreeProngIntermediate", "branchingRatio": 1, "tag": "THREE_ALPHA_BE", "Theta1": ISO(), "Phi1": PHI(),
                   "Theta2": ISO(), "Phi2": PHI(), "IntermediateStates": [{"mass": 7456.8945, "width": 5.57e-06, "branchingRatio": 1}]}],
        # point-like deposit: 12C recoil of effective (visible) energy dotE, chosen to give the charge of the dots in the data
        "dots": [{"type": "ParticleGun", "branchingRatio": 1, "tag": "PARTICLE_GUN", "Particle": p["dotParticle"], "Theta": ISO(), "Phi": PHI(),
                 "KineticEnergy": dist("EProviderGaus", meanE=p["dotE"], sigmaE=p["dotSigma"])}]}


def config(kind, full, p):
    generator = {"Verbosity": 0, "EventGenerator": {"RandomSeed": 1, "Beam": {
        "BeamGeometry": {"EulerAnglesNominal": {"phi": "-M_PI/2", "theta": "M_PI/2", "psi": 0.0}, "EulerAnglesActual": {"phi": 0.0, "theta": 0.0, "psi": 0.0},
                         "BeamPosition": {"x": 0, "y": p["beamY"], "z": 0}},
        "GammaEnergy": dist("EProviderGausBW", meanE=p["energy"], sigmaE=p["sigmaE"], resonanceE=p["res" + kind], resonanceWidth=p["resWidth"]) if p.get("res" + kind, 0)
                         else dist("EProviderGaus", meanE=p["energy"], sigmaE=p["sigmaE"])},
        "Vertex": {"VertexTransverse": dist("XYProviderGaussTail", meanX=0.0, meanY=0.0, flatR=p["flatR"], sigma=p["beamTail"]),
                   "VertexLongitudinal": dist("ZProviderUniform", minZ=-p["halfLength"], maxZ=p["halfLength"])},
        "Reactions": reactions(p)[kind]}}
    digitizer = {"StripResponsePath": p["response"], "sigmaXY": p["sigmaXY"], "sigmaZ": p["sigmaZ"], "peakingTime": int(p["peaking"]), "MeVToChargeScale": p["scale"],
                 "th2PolyPartitionX": 60, "th2PolyPartitionY": 40, "nStrips": 7, "nCells": 50, "nPads": 14, "subtractResponseDelay": True}
    trigger = {"TriggerArrival": p["triggerFull" if full else "triggerClean"]}
    if full:
        digitizer.update({"MeVToChargeScale": p["scaleFull"] or p["scale"], "driftDiffusionT": p["diffT"], "driftDiffusionL": p["diffL"], "driftSubCharges": 10, "timeTailFraction": p["tail"],
                          "timeTailTau": p["tailTau"], "eventGainSmear": p["gainSmear"]})
        trigger["TriggerThreshold"] = p["threshold"]
    ionisation = "GeantSim" if full else "ToyIonizationSimulator"
    modules = ["Generator", ionisation, "TriggerSimulator", "TrackTruncator", "TPCDigitizerSRC"] + (["TPCNoiseSimulator"] if full else []) + (["Track3DBuilder"] if p["track3D"] else []) + ["EventFileExporter"]
    settings = {
        "Generator": generator, "TriggerSimulator": trigger, "TrackTruncator": {"IncludeElectronicsRange": True}, "TPCDigitizerSRC": digitizer,
        "ToyIonizationSimulator": {"Temperature": p["temperature"], "Pressure": p["pressure"], "PointsPerMm": 10.0},
        "GeantSim": {"EnableAlphaStraggling": True, "AlphaMscModel": p["msc"], "EnableIonMsc": True, "NuclearStopping": bool(p["nuclearStopping"]), "IonStoppingModel": p["ionModel"], "Temperature": p["temperature"], "gas_mixture": {"co2": p["pressure"], "he": 0.0},
                     "magnetic_field": {"magnetic_field_ON": False, "magnetic_field_map": "", "magnetic_field_offset": 200},
                     "GeometryConfig": {"UseMaterials": False, "ModelPath": "", "MaterialColors": {}, "Solids": {}}},
        "TPCNoiseSimulator": {"NoiseProfile": p["noise"], "Model": "overlay", "OverlayMode": "asad", "EnableThermalNoise": True, "EnableFPNNoise": True,
                              "EnableCrosstalk": True, "EnableSaturation": True, "NoiseScale": 1.0, "CrosstalkScale": 1.0},
        "Track3DBuilder": {"simRecoHitFilter": {"recoClusterType": "fraction", "recoClusterThreshold": 35.0, "recoClusterConstantFractionThreshold": 0.1,
                                                "recoClusterDeltaStrips": 2, "recoClusterDeltaTimeCells": 5}},
        "EventFileExporter": {"FileName": "MC.root", "EnabledBranches": ["SimEvent", "PEventTPC"] + (["Track3D"] if p["track3D"] else []), "DisabledBranches": ["TPCData.myChargeArray*"]}}
    if p["stripQs"] > 0 or (p["gainU"], p["gainV"], p["gainW"]) != (1, 1, 1):      # the old builds do not know these keys
        settings["TPCNoiseSimulator"].update({"EnableStripSaturation": p["stripQs"] > 0, "StripSaturationCharge": p["stripQs"], "StripSaturationPower": p["stripPower"],
                                              "StripSaturationMode": p["stripMode"], "PlaneGainU": p["gainU"], "PlaneGainV": p["gainV"], "PlaneGainW": p["gainW"]})
    return {"EnableTiming": False, "ModuleSequence": modules, "GeometryConfig": p["geometry"], "ModuleConfiguration": {m: settings[m] for m in modules}}


def main():
    p = dict(P)
    for item in sys.argv[2:]:
        k, v = item.split("=", 1); assert k in p, k; p[k] = type(p[k])(v)
    os.makedirs(sys.argv[1], exist_ok=True)
    for full in (False, True):
        for kind in ("2prong", "O16", "O17", "O18", "3prong", "dots"):
            if kind == "O17" and not full: continue
            name = "mc_E826_%s_%s.json" % (kind, "full" if full else "clean")
            json.dump(config(kind, full, copy.deepcopy(p)), open(os.path.join(sys.argv[1], name), "w"), indent=2); print(name)
    json.dump(p, open(os.path.join(sys.argv[1], "parameters.json"), "w"), indent=2)


main()
