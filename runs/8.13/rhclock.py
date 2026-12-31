# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import numpy as np, datetime as D
from astropy.io import fits
H='~/work/check_l/light3/ring/'; FILES=[H+'hsi_20041227_202900_001.fits',H+'hsi_20041227_213300_001.fits']; U=2**20
def ut(h,m,s): return (D.datetime(2004,12,27,h,m)-D.datetime(1979,1,1)).total_seconds()+s
BACK=20
def words(t1,t2,files=FILES):
    W=[];P=[];F=[]
    for i,f in enumerate(files):
        h=fits.open(f); a=h[1].data; p=h[2].data; ct=np.array(a['COLLECT_TIME'],float); m=np.where((a['APP_ID']==100)&(ct>=t1)&(ct<t2))[0]
        if len(m)==0: continue
        W.append(np.frombuffer(p['DATA'][m][:,6:].tobytes(),'>u4').reshape(len(m),270).astype(np.int64)); P.append(np.rint(ct[m]*U).astype(np.int64)); F.append(np.full(len(m),i))
    return np.concatenate(W),np.concatenate(P),np.concatenate(F)
def clock(t1,t2,files=FILES,plant=None):
    W,P,F=words(t1,t2,files); w=W.ravel(); idx=w>>27; tm=(w>>4)&1023; pk=np.repeat(np.arange(len(W)),270)
    k=np.where(idx==31)[0]; full=(w[k]&0x7ffffff)*256; base=np.rint(np.median((P[pk[k]]-full)/U)*1)
    full=full+int(base)*U
    d=np.diff(tm,prepend=tm[0]); ev=np.where(idx!=31)[0]; x=tm[ev]; d=np.diff(x,prepend=x[0]); d=(d+BACK)%1024-BACK; run=np.cumsum(d)
    nx=np.searchsorted(ev,k); ok=nx<len(ev); k,full,nx=k[ok],full[ok],nx[ok]
    at=full+(x[nx]-(full%1024)+BACK)%1024-BACK
    seg=np.searchsorted(nx,np.arange(len(ev)),'right')-1; s0=np.maximum(seg,0); t=at[s0]+run-run[nx[s0]]
    slip=(run[nx[1:]]-run[nx[:-1]])-(at[1:]-at[:-1])
    f0=np.searchsorted(pk[ev],np.arange(len(P))); z=t[f0]-P; m=int(np.median(z)); out=np.rint((z-m)/1024).astype(int)
    e=w[ev]; return dict(z0=m,z=z,out=out,ut=t-m,t=t,idx=e>>27,ch=(e>>14)&8191,lv=e&15,pk=pk[ev],P=P,F=F,at=at,slip=slip,seg=seg,early=(x[nx]-(full%1024)+BACK)%1024-BACK,base=base)
