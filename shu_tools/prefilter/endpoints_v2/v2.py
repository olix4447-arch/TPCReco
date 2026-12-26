"""version 2 of the endpoints: slow tail subtracted, crosstalk pixels removed, ends = 12% edge of the charge along the local axis"""
from proto import *; from scipy.signal import lfilter
AT,LT=1.4e-3,13.0
def untail(z,x,a=AT,l=LT):
    """z'(t) = z(t) - a * sum over earlier t' of z'(t') exp(-(t-t')/l), per strip; only charge above 3 sigma makes a tail"""
    r=np.exp(-(x[1]-x[0])/l); s=np.zeros(z.shape[1]); o=np.empty_like(z); sd=z[FIRST:].std(); sd=np.median(np.abs(z[FIRST:]))/.6745
    for t in range(len(z)):
        s*=r; o[t]=z[t]-a*s; s+=np.where(o[t]>3*sd,o[t],0) if t>=FIRST-1 else 0
    return o
def prep(P,tail=True,xt=0.05,ns=NS,fr=FR):
    C=[]
    for z,x,y in P:
        w=untail(z,x) if tail else z; c=denoise(w,ns,fr)
        if c is None: return None
        if xt:
            a=np.where(c>=xt*c.max(1,keepdims=True),c,0); lab,k=ndimage.label(a>0,NB); q=ndimage.sum(a,lab,np.arange(1,k+1)); c=np.where(lab==1+np.argmax(q),a,0)
        if (c>0).sum()<3: return None
        C.append(c)
    return C
def reco(P,f=.12,**k):
    C=prep(P,**k)
    if C is None: return None
    E=[refine(c,x,y,far(c,x,y),f=f) for c,(z,x,y) in zip(C,P)]; return (*three(E),E,C)
