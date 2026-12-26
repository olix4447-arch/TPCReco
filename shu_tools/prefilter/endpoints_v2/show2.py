import sys,pickle; from v2 import *; from show import draw; import matplotlib.pyplot as plt
def pic(out,ids,k="data",mm=6):
    D=pickle.load(open(S+"cmp_%s.pkl"%k,"rb")); Ev={i:P for i,P in events(k) if i in ids}; f,ax=plt.subplots(len(ids),3,figsize=(13,3.4*len(ids)),squeeze=False)
    pj=lambda X:[np.column_stack([np.atleast_2d(X)[:,2],np.atleast_2d(X)[:,:2]@A[d]]) for d in range(3)]
    for r,i in enumerate(ids):
        q=D[i]
        for d in range(3):
            z,x,y=Ev[i][d]; c=denoise(z); a=ax[r,d]; draw(a,z,x,y,c,mm); a.set_aspect("auto"); a.plot(*q["old"][3][d].T,"o",c="magenta",mfc="none",ms=9,mew=1.6)
            if q["v2"]: a.plot(*q["v2"][3][d].T,"x",c="red",ms=9,mew=2)
            for n,col in(("std","white"),("shu","orange")):
                if q[n] is None: continue
                al,ca,vt=q[n]; L=pj(np.array([al,vt,ca]))[d]; a.plot(*L.T,"-",c=col,lw=1.3); a.plot(*L[1],"*",c=col,mec="k",ms=11)
            a.set_title("%d %s  L old %.0f v2 %.0f std %.0f shu %.0f  res v2 %.1f"%(i,"UVW"[d],N(q["old"][0][0]-q["old"][0][1]),N(q["v2"][0][0]-q["v2"][0][1]),N(q["std"][0]-q["std"][1]),N(q["shu"][0]-q["shu"][1]),q["v2"][1]),fontsize=8)
    f.tight_layout(); f.savefig(out,dpi=68)
if __name__=="__main__":
    D=pickle.load(open(S+"cmp_data.pkl","rb")); de=lambda a,X:min(max(N(a[0]-X[0]),N(a[1]-X[1])),max(N(a[0]-X[1]),N(a[1]-X[0])))
    bad=sorted((i for i in D if D[i]["v2"][1]>2),key=lambda i:-D[i]["v2"][1]); st=sorted((i for i in D if de(D[i]["std"],D[i]["v2"][0])>10),key=lambda i:-de(D[i]["std"],D[i]["v2"][0])); print("residual>2",[(i,round(D[i]["v2"][1],1)) for i in bad]); print("std",len(st),st); print("both",len(set(st)&set(bad)))
    pic("bad.png",bad[1:8]); pic("std.png",[i for i in st if i not in bad][:7])
