# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import warnings,numpy as np; warnings.filterwarnings('ignore')
from astropy.io import fits
def words(f,a,b):
    d=fits.open(f)[1].data; T=d['Time']; out={}
    for t in np.unique(T[(T>=a)&(T<b)]):
        k=np.where(T==t)[0]; k=k[np.argsort(d['PartRowSeq'][k],kind='stable')]
        N=set(int(x) for x in d['NumberOfEvents'][k]); assert len(N)==1,(t,N); n=N.pop()
        w=d['EventWords'][k].astype(np.int64).ravel()&0xffff; assert n<=len(w); out[float(t)]=(w[:n],int(d['LostEvents'][k][0]))
    return out
def photons(f1,f2,a,b,step,say=False):
    A,B=words(f1,a,b),words(f2,a,b); rows=[]
    for t in sorted(A):
        if t not in B: print('NO PARTNER BLOCK',t); continue
        (u,l),(v,_)=A[t],B[t]; n=min(len(u),len(v))
        if len(u)!=len(v) and say: print('uneven',t,len(u),len(v))
        u,v=u[:n],v[:n]; mk=(u>>15)==0; same=(mk==((v>>15)==0)).mean()
        tick=np.cumsum(mk)-1; ph=~mk
        x=t+tick[ph]/128+(u[ph]&1)/256+(v[ph]&0xfff)*9.5367431640625e-7
        rows.append(dict(t=t,x=x,ticks=int(mk.sum()),cover=mk.sum()/128,lost=l,same=same,pcu=(u[ph]>>12)&7,chan=(u[ph]>>1)&255,back=int((np.diff(x)<-1e-6).sum()),flags=np.unique(u[mk]&7,return_counts=True)))
        if say: r=rows[-1]; print('%.0f photons %6d ticks %5d = %6.3f s of %g  lost %6d  halves match %.5f  out of order %d  pcu %s flags %s'%(t,len(x),r['ticks'],r['cover'],step,l,same,r['back'],np.bincount(r['pcu'],minlength=5),dict(zip(*[q.tolist() for q in r['flags']]))))
    return rows
