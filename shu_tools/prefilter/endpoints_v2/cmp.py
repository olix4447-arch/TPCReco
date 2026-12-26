import sys,glob,pickle; from v2 import *; import ev,uproot
k=sys.argv[1]; T=ev.truth(k) if k not in("data","second") else None; ok=ev.sel(k)[1] if T else None; R={}
for n in("std","shu"):
    for f in glob.glob(S+"reco/%s/%s_*.root"%(n,k)):
        for e in uproot.open(f)["trackTree/track"].array(library="np"): R[n,int(e["eventId"])]=[np.array([e[c+w] for c in "xyz"],float) for w in("AlphaEnd","CarbonEnd","Vtx")]
out={}
for i,P in events(k):
    if T and not(ok[i] and T[i][2]): continue
    o={"old":run(P,"old"),"axis":reco(P,tail=False,xt=0),"tail":reco(P,xt=0),"v2":reco(P)}; r={m:(q[0],q[1],q[2],q[3]) if q else None for m,q in o.items()}
    for n in("std","shu"): r[n]=R.get((n,i))
    r["truth"]=T[i] if T else None; out[i]=r
pickle.dump(out,open(S+"cmp_%s.pkl"%k,"wb"))
