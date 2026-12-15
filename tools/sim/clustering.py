import json, numpy as np
from scipy.spatial import cKDTree
import sys; D=sys.argv[1]; L=160.; h=0.6766
sim=json.load(open(f'{D}/web/sim.json')); shmr=json.load(open(f'{D}/web/shmr_shuntov25.json'))
RB=np.logspace(-1,np.log10(40),22); RC=np.sqrt(RB[1:]*RB[:-1])
hz=np.load(f'{D}/halos_z0_full.npy'); cen=hz[:,:3]; lgM=hz[:,3]
b=shmr[0]; x,y=np.array(b['lgMh']),np.array(b['lgMs'])
lm=lgM-np.log10(h); ms=np.interp(lm,x,y)
s0=(y[3]-y[0])/(x[3]-x[0]); s1=(y[-1]-y[-4])/(x[-1]-x[-4])
ms[lm<x[0]]=y[0]+s0*(lm[lm<x[0]]-x[0]); ms[lm>x[-1]]=y[-1]+s1*(lm[lm>x[-1]]-x[-1])
rng=np.random.default_rng(11); ms=ms+0.2*rng.standard_normal(len(ms))
xm=np.array(sim['clustering']['xi_mm'])
out=[]
for thr in (10.0,10.5,11.0,11.3):
    m=ms>thr; t=cKDTree(cen[m],boxsize=L); n=m.sum()
    dd=np.diff(t.count_neighbors(t,RB,cumulative=True).astype(float))
    rr=n*(n-1)/L**3*4/3*np.pi*np.diff(RB**3); xi=dd/rr-1
    bb=np.sqrt(np.clip(xi/xm,0,None)); bl=float(np.median(bb[(RC>6)&(RC<25)]))
    lMh=float(np.median(lgM[m]))
    out.append({"thr":thr,"n":int(n),"nd":float(n/L**3),"xi":[float('%.4g'%v) if d>5 else None for v,d in zip(xi,dd)],"bias":round(bl,3),"lgMh_med":round(lMh,2)})
    print(thr,n,round(bl,3),lMh)
sim['clustering']['gal']=out
json.dump(sim,open(f'{D}/web/sim.json','w'),separators=(',',':'))
