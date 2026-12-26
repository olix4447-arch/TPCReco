import glob,uproot,numpy as np
from scipy import ndimage
S="/tmp/claude-1000/s/904059808132/scratchpad/algo/"; NS,FR,FIRST=2.6,0.08,11; NB=ndimage.generate_binary_structure(2,1)
def events(kind):
    """yields (event id, [(map, time, strip)] * 3)"""
    for n in sorted(glob.glob(S+"maps2/%s_*.root"%kind)):
        with uproot.open(n) as f:
            for i in sorted({int(k[2:].split("_")[0]) for k in f.keys()}):
                P=[]
                for p in "UVW": z,xe,ye=f["ev%d_%s"%(i,p)].to_numpy(); P.append((z,(xe[1:]+xe[:-1])/2,(ye[1:]+ye[:-1])/2))
                yield i,P
def denoise(z,ns=NS,fr=FR):
    q=z[FIRST-1:]; mu,sd=q.mean(),q.std(ddof=1); a=np.where(z<mu+ns*sd,0,z); lab,k=ndimage.label(a>fr*a.max(),NB)
    if not k: return None
    s=np.bincount(lab.ravel()); s[0]=0; return np.where(lab==s.argmax(),z,0)
