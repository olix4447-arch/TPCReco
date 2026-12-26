"""Causes of wrong endpoints and test of other rules (printed). Usage: endpoint_causes.py"""
import numpy as np, itertools, mcdata as M
from endpoint_check import *
for v,k in (("full","2prong"),("full","3prong")):
    r=load(v,k); m=r["ok"]; n=np.arange(len(m)); print("\n==",v,k)
    ap=r["allp"]; pl=r["plane"]
    # own most distant pair of each projection
    d=np.nan_to_num(np.linalg.norm(ap[:,:,None]-ap[:,None],axis=4),nan=-1); own=np.zeros((len(m),3),bool); same=own.copy(); near=own.copy()
    for p in range(3):
        j=d[...,p].reshape(len(m),-1).argmax(1); i=np.column_stack([j//4,j%4]); same[:,p]=(np.sort(i,1)==np.sort(r["idx"],1)).all(1)
        T=np.stack([ap[n,i[:,0],p],ap[n,i[:,1],p]],1); own[:,p]=np.minimum(np.linalg.norm(pl[:,:,p]-T,axis=2).max(1),np.linalg.norm(pl[:,::-1,p]-T,axis=2).max(1))<5
        g=np.linalg.norm(pl[:,:,p][:,:,None]-ap[:,:,p][:,None],axis=3); near[:,p]=(np.nanmin(g,2)<5).all(1)
    print("projection has the same most distant pair as 3D:",same[m].mean(0).round(3),"all planes",same[m].all(1).mean().round(3))
    print("2D ends = own most distant pair <5 mm:",own[m].mean(0).round(3)," each 2D end near some true end:",near[m].mean(0).round(3))
    # does each 3D end lie at the end of any particle
    g=np.linalg.norm(r["reco"][:,:,None]-r["P"][:,None],axis=3); some=(np.nanmin(g,2)<5).all(1); bad=m&(r["max"]>=5)
    print("bad",bad.sum(),"| both 3D ends at a true end of some particle",(bad&some).sum(),"| planes disagree on the pair",(bad&~same.all(1)).sum())
    # ambiguity: second pair almost as long
    D=np.nan_to_num(np.linalg.norm(r["P"][:,:,None]-r["P"][:,None],axis=3),nan=-1)[:, *np.triu_indices(4,1)]; s=np.sort(D,1); gap=s[:,-1]-s[:,-2]
    for a,b in((0,2),(2,5),(5,10),(10,99)): q=m&(gap>=a)&(gap<b); print("gap",a,b,q.sum(),"eff5 %.1f%%"%(100*(r["max"][q]<5).mean()) if q.sum() else "")
    res=r["t"]["thirdPlaneResidual"]
    for c in(2,3,4,5): q=m&(res<c); print("residual <",c,"keeps %.1f%%"%(100*q.sum()/m.sum()),"eff5 of kept %.1f%%"%(100*(r["max"][q]<5).mean()),"bad kept",(bad&q).sum(),"/",bad.sum())
    # alternative rule: all 6 combinations, smallest residual to the third plane
    R=[]; 
    for (a,b),sw in itertools.product(PAIRS,(0,1)):
        c=3-a-b; E=[]
        for q in(0,1):
            g2=1-q if sw else q; xy=(np.linalg.inv(A[[a,b]])@np.stack([pl[:,q,a,1],pl[:,g2,b,1]])).T; E.append(np.column_stack([.5*(pl[:,q,a,0]+pl[:,g2,b,0]),xy@A[c]]))
        E=np.stack(E,1); tdiff=np.hypot(pl[:,0,a,0]-pl[:,sw,b,0],pl[:,1,a,0]-pl[:,1-sw,b,0])
        R.append((np.minimum(*(np.linalg.norm(E-pl[:,o,c],axis=2).mean(1) for o in([0,1],[1,0]))),tdiff))
    R=np.array(R); 
    for name,score in(("time only",R[:,1]),("residual only",R[:,0]),("residual+time",R[:,0]+R[:,1]),("hypot",np.hypot(R[:,0],R[:,1]))):
        c=score.argmin(0); e=r["alt"][c,n]; print("rule",name,"both ends <3: %.1f%% <5: %.1f%% <10: %.1f%%"%tuple(100*(e[m]<x).mean() for x in(3,5,10)))
    print("current","<3: %.1f%% <5: %.1f%% <10: %.1f%%"%tuple(100*(r["max"][m]<x).mean() for x in(3,5,10)),"| best possible <5: %.1f%%"%(100*(r["alt"].min(0)[m]<5).mean()))
    print("eff5 after the two cuts %.1f%%"%(100*(r["max"][m&r["t"]["cut2"]]<5).mean()),"median residual",np.median(res[m&r["t"]["cut2"]]).round(2))
    if k=="2prong":
        w=np.where(r["swapped"][:,None],r["cross"],r["direct"]); heavy=r["idx"]==1
        for re,nm in((1,"16O"),(3,"18O")):
            q=m&(r["t"]["reaction"]==re); print(nm,"eff5 %.1f%%"%(100*(r["max"][q]<5).mean()),"alpha end err",np.median(w[q][~heavy[q]]).round(2),"carbon end err",np.median(w[q][heavy[q]]).round(2))
d=M.data(); c=d["contained"]; print("data residual contained",np.percentile(d["thirdPlaneResidual"][c],[16,50,84]).round(2),"< 3 mm",(d["thirdPlaneResidual"][c]<3).mean().round(3)); t=M.mc("full","2prong"); print("mc 2prong",np.percentile(t["thirdPlaneResidual"][t["contained"]],[16,50,84]).round(2),(t["thirdPlaneResidual"][t["contained"]]<3).mean().round(3))
