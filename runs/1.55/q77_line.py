# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os
import numpy as np
B=os.path.expanduser('~/repo/arxiv_one_readout/'); at=lambda d:np.exp(1j*np.radians(d)); mid=lambda v:np.median(v.real)+1j*np.median(v.imag); P=[]
for r in ('flipcheck_run','flipcheck_run2'):
    j=json.load(open(B+r+'/flipjob_ibm_kingston.json')); z=np.load(B+r+'/flipraw_ibm_kingston.npz'); e,q=j['E'].index(85),j['S'].index(77); cal=lambda n:[mid(np.concatenate([z['c_%d'%i][:,n] for i,m in enumerate(j['meta']) if m['arm']=='CAL' and m['state']==s])) for s in '01']; a0,a1=cal(85); b0,b1=cal(77)
    for i,m in enumerate(j['meta']):
        if m['arm']=='S' and m['mode'][0]=='M': w=z['fin_%d'%i][:,q]; P.append((r,m,np.stack([(z['m%d_%d'%(k,i)][:,e]-a0)/(a1-a0) for k in range(m['N'])],1),np.sign(((w-(b0+b1)/2)*np.conj(b0-b1)).real)))
A=np.concatenate([p[2].ravel() for p in P]); best=None
for t in (.5+1j,.5-1j,1.5+.8j,1.5-.8j):
    K=np.array([0,1,t])
    for _ in range(60): l=abs(A[:,None]-K).argmin(1); K=np.array([mid(A[l==k]) if (l==k).sum()>20 else K[k] for k in range(3)])
    s=np.minimum(abs(A[:,None]-K).min(1),1).sum()
    if best is None or s<best[0]: best=(s,K,np.bincount(l,minlength=3))
K=best[1]; print('q85 reading points: %d in 0, %d in 1, %d above'%tuple(best[2])); Q={}
for r,m,V,s in P:
    l=abs(V[...,None]-K).argmin(-1); N=m['N']; k=np.cumprod((l==2)[:,::-1],1).sum(1); clean=np.array([(l[a,:N-k[a]]==0).all() for a in range(len(k))])
    for n in range(N): Q.setdefault((r,N,m['copy'],n),{})[m['setting']]=s[clean&(k==n)]
def line(lo,start,step):
    a=b=n=0
    for (r,N,c,k),o in Q.items():
        if k<lo: continue
        w=(Q[r,N,c,0]['XX'].mean()+1j*Q[r,N,c,0]['YY'].mean())*at(start+step*k)
        for h,x in (('XX',w.real),('YY',w.imag)): a+=o[h].sum()*x; b+=x*x*len(o[h]); n+=len(o[h])
    return n,a/b,b**-.5
for lo,nm in ((2,'up for two or more pulses'),(1,'up for one or more')):
    print(nm+', %d shots: '%line(lo,0,0)[0]+', '.join('%s %.2f (%.2f)'%((t,)+line(lo,s,d)[1:]) for t,s,d in (('60 degrees a pulse',-3,-60),('65 a pulse',-3,-65),('no step',0,0),('60 the other way',-3,60))))
