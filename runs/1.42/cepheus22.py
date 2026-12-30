# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys,os,io,contextlib,numpy as np
sys.dont_write_bytecode=True; H=os.path.expanduser('~/'); os.chdir(H+'repo/experts/rigetti/grow32/tone8')
sys.path.insert(0,os.getcwd()); src=open('like8.py').read().split("print('spectators'")[0]; exec(src)
adj=[6,13,16,18,21,23,28,31,36,48,53,56,58,61,63,66,71,73,81,95,103,105]; I=np.array([sp.index(q) for q in adj if q in sp]); print('names',len(I),'of',len(adj))
def sl(a,b,off=True,NS=NS):
    d=[];w=[]
    for n in NS:
        u,v=XY('now',a,n),XY('now',b,n); A=u[0]-1j*u[1];B=v[0]-1j*v[1]; d.append(np.angle(A*np.conj(B))); w.append(np.minimum(abs(A),abs(B))*np.sqrt(u[2]))
    k=np.array(NS,float); d=np.degrees(np.unwrap(np.array(d),axis=0)); s=((k-k.mean())[:,None]*d).sum(0)/((k-k.mean())**2).sum() if off else (k[:,None]*d).sum(0)/(k**2).sum(); return s[I],np.array(w)[:,I],d[:,I]
def bt(x,s=1): g=np.random.default_rng(s); b=np.median(x[g.integers(0,len(x),(4000,len(x)))],axis=1); return '%.2f [%.2f, %.2f]'%(np.median(x),*np.percentile(b,[2.5,97.5]))
on,w1,d1=sl('ON','OFF'); de,w2,d2=sl('DET','OFF');
print('all 22, like8 way: on',bt(-on),'| off',bt(-de))
o0,_,_=sl('ON','OFF',False); e0,_,_=sl('DET','OFF',False); print('all 22, through zero: on',bt(-o0),'| off',bt(-e0))
m=np.minimum(w1,w2).min(0);
for c in np.sort(m)[::-1][9:15]:
    k=m>=c; print('names with every arrow over %.1f errors: n %d'%(c,k.sum()),'| like8 on',bt(-on[k]),'off',bt(-de[k]),'| zero on',bt(-o0[k]),'off',bt(-e0[k]),[adj[i] for i in np.where(k)[0]])
for thr in (2,3,4,5):
    for nm,W in (('tone arms',w1),('all arms',np.minimum(w1,w2))):
        k=W.min(0)>=thr; print(thr,nm,'n',k.sum(),'like8 on',bt(-on[k]) if k.any() else '','zero on',bt(-o0[k]) if k.any() else '')
a2,_,_=sl('ON','OFF',True,[1,2]); print('two pulses alone on',bt(-a2))
print('--- looking for the 12-name set: how readable was drawn is not on file, so every rule tried is printed when it leaves 12')
ARM=('ON','OFF','DET','OFF2'); L={(a,n):np.hypot(*XY('now',a,n)[:2])[I] for a in ARM for n in (1,2,3,4,6,8)}; Er={(a,n):L[a,n]*np.sqrt(XY('now',a,n)[2]) for a,n in L}
import itertools; seen=set()
for arms in (('OFF',),('ON','OFF'),('ON','OFF','DET'),ARM):
    for ns in ((6,),(1,2,3,4,6),(1,2,3,4,6,8),(8,)):
        for agg in ('min','median','mean'):
            M=np.array([L[a,n] for a in arms for n in ns]); v=getattr(np,agg)(M,axis=0)
            for thr in (.05,.1,.15,.2,.25,.3,.35,.4,.5):
                k=v>=thr
                if k.sum()==12:
                    key=tuple(np.where(k)[0]);
                    if key in seen: continue
                    seen.add(key); print(arms,ns,agg,thr,'| on',bt(-on[k]),'off',bt(-de[k]),'| |on|',bt(abs(on[k])),'|off|',bt(abs(de[k])),'| zero on',bt(-o0[k]),'off',bt(-e0[k]),[adj[i] for i in key])
