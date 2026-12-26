import sys; from lib import *
k=sys.argv[1]; R=[]; ne=0
for i,P in events(k):
    ne+=1
    if ne>50: break
    for d,(z,x,y) in enumerate(P):
        c=denoise(z)
        if c is None: continue
        big=ndimage.maximum_filter(c>0,size=(41,15)); qt=c.sum(1); act=qt>0.2*qt.max(); off=np.zeros(len(x),bool); off[FIRST:-10]=True; off&=~ndimage.maximum_filter(qt>0,size=81)
        m=(~big)&act[:,None]; n=(~big)&off[:,None]
        if m.sum()<200 or n.sum()<200: continue
        sd=z[n].std(); R.append((d,z[m].mean()-z[n].mean(),qt[act].mean(),z[m].std()/sd,(z[m]>5*sd).mean(),(z[n]>5*sd).mean(),(z[m]<-5*sd).mean(),z[m].max()/c.max(),sd))
R=np.array(R)
print("%-7s events %d planes %d | off-track / track charge per time bin %.2e | sd %.1f, ratio with/without signal %.3f | >5sd with signal %.1e without %.1e | <-5sd %.1e | largest off-track pixel / track max: median %.3f 90%% %.3f"%(k,ne,len(R),np.median(R[:,1]/R[:,2]),np.median(R[:,8]),np.median(R[:,3]),R[:,4].mean(),R[:,5].mean(),R[:,6].mean(),np.median(R[:,7]),np.percentile(R[:,7],90)))
