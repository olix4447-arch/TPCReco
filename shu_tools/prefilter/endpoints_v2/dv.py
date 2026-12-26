"""data: tpcReco variants against the v2 ends and against the image itself. dv.py NAME..."""
import sys,glob,pickle; from proto import *; K=sys.argv.pop(1)
D=pickle.load(open(S+"cmp_%s.pkl"%K,"rb")); de=lambda a,X:min(max(N(a[0]-X[0]),N(a[1]-X[1])),max(N(a[0]-X[1]),N(a[1]-X[0])))
use=[i for i in D if D[i]["v2"] and D[i]["v2"][1]<3]     # events whose three planes agree
for n in sys.argv[1:]:
    R={int(e["eventId"]):e for f in glob.glob(S+"reco/%s/%s_*.root"%(n,K)) for e in uproot.open(f)["trackTree/track"].array(library="np")}; g=[(i,R[i]) for i in use if i in R]
    if not g: print(n,"no files"); continue
    d=np.array([de([np.array([e[c+w] for c in "xyz"],float) for w in("AlphaEnd","CarbonEnd")],D[i]["v2"][0]) for i,e in g]); L=np.array([e["length"]-N(D[i]["v2"][0][0]-D[i]["v2"][0][1]) for i,e in g]); seg=np.array([e["nSegments"] for _,e in g]); lo=np.array([e["dEdxFitLoss"] for _,e in g])
    print("%-9s n=%3d of %d | worse end med %.1f mm, <5 %3.0f%%, >10 mm %4.1f%%, >20 mm %4.1f%% | length - v2 med %.1f | one segment only %4.1f%% | dE/dx loss>0.005 %4.1f%%"%(n,len(g),len(use),np.median(d),100*(d<5).mean(),100*(d>10).mean(),100*(d>20).mean(),np.median(L),100*(seg<2).mean(),100*(lo>.005).mean()))
