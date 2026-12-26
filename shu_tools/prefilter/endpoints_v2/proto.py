"""prototype of better 2D ends. old = prefilter (2.6 sigma, two most separated pixels); new = local thresholds + half-maximum edge on the track axis"""
from lib import *; from scipy.spatial.distance import cdist
A=np.array([[0,1.0],[np.sqrt(3)/2,-.5],[-np.sqrt(3)/2,-.5]]); PAIRS=((0,1),(0,2),(1,2)); N=np.linalg.norm
def far(c,x,y):
    i,j=np.nonzero(c); p=np.column_stack([x[i],y[j]]); d=cdist(p,p); a,b=np.unravel_index(d.argmax(),d.shape); return p[[a,b]]
def clean2(z,x,tail=0.12,xt=0.06,back=60.):
    """pixels below `tail` of the largest earlier signal of the same strip (slow tail) or below `xt` of the largest signal of the same time bin (crosstalk) are removed"""
    c=denoise(z)
    if c is None: return None
    n=max(1,int(round(back/(x[1]-x[0])))); past=ndimage.maximum_filter1d(c,n,axis=0,origin=(n-1)//2 if n%2 else n//2-1); a=np.where((c>=tail*past)&(c>=xt*c.max(1,keepdims=True)),c,0)
    lab,k=ndimage.label(a>0,NB)
    if not k: return None
    q=ndimage.sum(a,lab,np.arange(1,k+1)); return np.where(lab==1+q.argmax(),a,0)
def refine(c,x,y,e,R=12.,f=0.5,step=0.5):
    i,j=np.nonzero(c); p=np.column_stack([x[i],y[j]]); w=c[i,j]; out=[]; L=N(e[0]-e[1])
    for k in (0,1):
        r=min(R,0.5*L); m=N(p-e[k],axis=1)<r
        if m.sum()<6: out.append(e[k]); continue
        ctr=np.average(p[m],axis=0,weights=w[m]); cov=np.cov((p[m]-ctr).T,aweights=w[m]); u=np.linalg.eigh(cov)[1][:,1]
        if (e[k]-ctr)@u<0: u=-u
        s=(p-ctr)@u; t=(p-ctr)@np.array([-u[1],u[0]]); m=(np.abs(t)<6)&(s>-r); g=np.arange(-r,s[m].max()+3,step)
        # charge per mm along the local axis, smeared with 0.7 mm (one pixel)
        h=(w[m][None]*np.exp(-0.5*((g[:,None]-s[m][None])/0.7)**2)).sum(1); inner=h[g>g[-1]-3-8]; top=h[(g>s[m].max()-10)].max(); q=np.flatnonzero(h>f*top)[-1]
        se=g[q]+(step*(h[q]-f*top)/(h[q]-h[q+1]) if q+1<len(h) and h[q]>h[q+1] else 0)
        n=m&(np.abs(s-se)<2.5); te=np.average(t[n],weights=w[n]) if n.any() else 0.; out.append(ctr+se*u+te*np.array([-u[1],u[0]]))
    return np.array(out)
def three(E):
    """3D ends from the pair of planes with the best agreement in time; both pairings of the ends, third plane as a check"""
    B=None
    for a,b in PAIRS:
        for sw in (0,1):
            eb=E[b][::-1] if sw else E[b]; dt=np.hypot(*(E[a][:,0]-eb[:,0])); P=np.array([[*np.linalg.solve(A[[a,b]],[E[a][k,1],eb[k,1]]),(E[a][k,0]+eb[k,0])/2] for k in(0,1)]); c=3-a-b
            pr=np.column_stack([P[:,2],P[:,:2]@A[c]]); r=min(N(pr-E[c][s],axis=1).mean() for s in(slice(None),slice(None,None,-1)))
            if B is None or r+dt<B[0]: B=(r+dt,P,r,dt)
    return B[1],B[2],B[3]
def run(P,mode,**k):
    E,C=[],[]
    for z,x,y in P:
        c=denoise(z) if mode in("old","axis") else clean2(z,x,**k)
        if c is None or (c>0).sum()<3: return None
        e=far(c,x,y); e=e if mode in("old","clean") else refine(c,x,y,e); E.append(e); C.append(c)
    X,r,dt=three(E); return X,r,dt,E,C
