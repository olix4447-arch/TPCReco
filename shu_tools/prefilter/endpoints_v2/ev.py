"""errors of the ends and of the vertex against the MC truth; events that pass the cuts of the analysis. ev.py NAME..."""
import sys,os,uproot,numpy as np
S="/tmp/claude-1000/s/904059808132/scratchpad/algo/"; M="/home/jovyan/HIgS_analysis/shu_output/mc/E826_110_20k_tuned/full/"; N=np.linalg.norm
def truth(k,p="000"):
    t=uproot.open(M+"%s/mc_%s_%s.root"%(k,k,p))["TPCData/SimEvent"]; g=lambda b:t["tracks/tracks."+b].array().tolist(); c=lambda q:[q[a] for a in("fX","fY","fZ")]
    return [(np.array(c(a[0])),np.array([c(q) for q in b]),all(i)) for a,b,i in zip(g("startPos"),g("stopPos"),g("isFullyContained"))]
def sel(k):
    t=uproot.open(M+k+"/all_events/prefilter.root")["prefilter"].arrays(["chunk","eventID","skipped","clusterTotalCharge","avgEndpointDist"]+["endpoint%d_%s"%(e,c) for e in(1,2) for c in "xyz"],library="np",entry_stop=200)
    assert (t["chunk"]==t["chunk"][0]).all(); return t,(t["skipped"]==0)&(t["clusterTotalCharge"]>18e4)&(t["avgEndpointDist"]>12)
if __name__=="__main__":
    print("%-9s %-7s %4s | %-22s | %-24s | %-20s | %s"%("name","MC","n","both ends <3 / <5 mm","length reco-true 16/50/84%","vertex med / <5 mm","alpha end wrong side"))
    for n in sys.argv[1:]:
        for k in ("O16","O17","O18","3prong"):
            f=S+"reco/%s/%s_000.root"%(n,k)
            if n!="prefilter" and not os.path.exists(f): continue
            T=truth(k); P,ok=sel(k); R=None if n=="prefilter" else uproot.open(f)["trackTree/track"].array(library="np"); r={} if R is None else {int(e["eventId"]):e for e in R}; o=[]
            for i in range(200):
                v,s,ins=T[i]
                if not ok[i] or not ins: continue
                a=np.vstack([s,v]); d=N(a[:,None]-a[None],axis=2); p,q=np.unravel_index(d.argmax(),d.shape); L=d.max()
                if n=="prefilter": A,B=(np.array([P["endpoint%d_%s"%(e,c)][i] for c in "xyz"]) for e in(1,2)); V=None
                elif i in r: e=r[i]; A,B,V=(np.array([e[c+w] for c in "xyz"]) for w in("AlphaEnd","CarbonEnd","Vtx")); 
                else: o.append((99,np.nan,99,1)); continue
                er=min(max(N(A-a[p]),N(B-a[q])),max(N(A-a[q]),N(B-a[p]))); al=s[N(s-v,axis=1).argmax()]; ot=max((x for x in s if x is not al),key=lambda x:N(x-al)) if len(s)>1 else v
                j=N(s-v,axis=1).argmax(); al=s[j]; ot=np.delete(s,j,0); ot=ot[N(ot-al,axis=1).argmax()]
                o.append((er,N(A-B)-L,np.nan if V is None else N(V-v),N(A-al)>N(A-ot)))
            o=np.array(o,float); print("%-9s %-7s %4d | %5.0f%% %5.0f%%           | %6.1f %6.1f %6.1f     | %5.1f mm %4.0f%%       | %4.0f%%"%(n,k,len(o),100*(o[:,0]<3).mean(),100*(o[:,0]<5).mean(),*np.nanpercentile(o[:,1],[16,50,84]),np.nanmedian(o[:,2]) if n!="prefilter" else np.nan,100*(o[:,2]<5).mean(),100*o[:,3].mean()))
