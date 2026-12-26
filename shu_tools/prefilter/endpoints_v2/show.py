"""show.py OUT.png KIND ID,ID,...  raw maps (zoomed) of events with the endpoints of the prefilter"""
import sys; from lib import *; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.colors import LogNorm
from scipy.spatial.distance import cdist
def ends(c,x,y):
    i,j=np.nonzero(c); p=np.column_stack([x[i],y[j]]); d=cdist(p,p); a,b=np.unravel_index(d.argmax(),d.shape); return p[[a,b]]
def draw(ax,z,x,y,c,m=10):
    i,j=np.nonzero(c); ax.pcolormesh(x,y,np.where(z>8,z,np.nan).T,norm=LogNorm(10,max(z.max(),100)),cmap="viridis",rasterized=True); ax.contour(x,y,(c>0).T,[0.5],colors="r",linewidths=.6); ax.set_xlim(x[i].min()-m,x[i].max()+m); ax.set_ylim(y[j].min()-m,y[j].max()+m); ax.set_aspect("equal","box")
if __name__=="__main__":
    ids=list(map(int,sys.argv[3].split(","))); E={i:P for i,P in events(sys.argv[2]) if i in ids}; f,A=plt.subplots(len(ids),3,figsize=(13,3.7*len(ids)),squeeze=False)
    for r,i in enumerate(ids):
        for d in range(3):
            z,x,y=E[i][d]; c=denoise(z); draw(A[r,d],z,x,y,c); e=ends(c,x,y); A[r,d].plot(*e.T,"o-",c="magenta",mfc="none",lw=.8); A[r,d].set_title("%d %s L=%.1f"%(i,"UVW"[d],np.hypot(*(e[0]-e[1]))),fontsize=9)
    f.tight_layout(); f.savefig(sys.argv[1],dpi=65)
