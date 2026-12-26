#!/usr/bin/env python3
"""Effect of the 7 mm limit of the third plane and of the two cuts, for the 2.6 sigma files of run_scan.sh. Usage: scan_gap_cuts.py OUT.json"""
from scan_eval import *
O="/home/jovyan/HIgS_analysis/shu_output/"; S=O+"tests/scan_E826/mc"; TR={}
for k in KIND:
    f=sorted(glob.glob(S+"/mc_%s_*.root"%k))[:6]
    if not f: continue
    T=[truth(O+"mc/E826_110_10k/full/%s/%s"%(k,os.path.basename(x)),200) for x in f]; TR[k]=(f,*(np.concatenate([a[j] for a in T]) for j in (0,1)))
tr=[k for k in TR if k!="dots"]
R={"gap":[[g]+[[100*(quality(tree(TR[k][0],"n26",g),*TR[k][1:])[0][TR[k][2]]<c).mean() for c in (5,3)] for k in tr] for g in (-1,3,5,7,9,12,20)],"kinds":tr}
df=sorted(glob.glob(O+"tests/scan_E826/data/*.root")); d=tree(df,"n26"); ts={k:tree(v[0],"n26") for k,v in TR.items()}
R["cutKinds"]=list(ts); R["cuts"]=[[q,l,int(cuts(d,q,l).sum())]+[100*cuts(t,q,l).mean() for t in ts.values()] for q,l in ((180e3,12),(150e3,12),(165e3,12),(200e3,12),(220e3,12),(180e3,10),(180e3,14),(180e3,16),(180e3,0))]
json.dump(R,open(sys.argv[1],"w"),indent=1); print(json.dumps(R))
