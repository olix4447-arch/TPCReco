import sys; from proto import *
k=sys.argv[1]; prof=[]; show={1968,2825} if k=="data" else set()
for i,P in events(k):
    for d,(z,x,y) in enumerate(P):
        c=denoise(z)
        if c is None: continue
        sm=c.max(); dt=x[1]-x[0]; n=int(2/dt)
        if i in show:
            j=np.flatnonzero((c>0).any(0)); h=z[:,j[0]-1:j[-1]+2].sum(1); print(i,"UVW"[d],"charge per 2 mm of time, % of max:",[int(round(100*v)) for v in (np.add.reduceat(h,np.arange(0,len(h),n))/np.add.reduceat(h,np.arange(0,len(h),n)).max())[4:45]])
        # strips crossed by the track quickly: signal long after the end of the pulse, relative to the charge of the strip
        for s in np.flatnonzero((c>0).any(0)):
            t=np.flatnonzero(c[:,s]>0); q=c[:,s].sum()
            if t[-1]-t[0]>12/dt or c[:,s].max()<300: continue
            a=t[-1]; r=[]
            for lo in (4,8,12,18,24,32,40):
                w=z[a+int(lo/dt):a+int((lo+4)/dt),s]; r.append(w.mean()/dt/q*dt if len(w)>=int(4/dt)-1 else np.nan)
            prof.append([d]+r)
prof=np.array(prof); print(k,"strips",len(prof),"tail per time bin / charge of the pulse [1e-4], 4..44 mm after the pulse:",(1e4*np.nanmean(prof[:,1:],0)).round(2),"-> sum of the tail 4-44 mm: %.1f%%"%(100*np.nansum(np.nanmean(prof[:,1:],0)*np.array([4,4,5,6,7,8,6])/ (0.197))))
