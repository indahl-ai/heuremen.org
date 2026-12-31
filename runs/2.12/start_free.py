# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,sys,collections,numpy as np
F=sys.argv[1] if len(sys.argv)>1 else os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-21-measurements/processors_apparatus/data')
J=json.load(open(os.path.join(F,'time_runs_ruler_copies.json')))['runs']; W=np.array([30.,100,300,600]); cl=lambda x:np.clip(x,.02,.98)
def load(r):
    a=np.array(r['rows'] if not isinstance(r['rows'],str) else json.loads(r['rows']),float); return a[:,0].astype(int),a[:,1:13].reshape(-1,3,4),a[:,13:15]
def boot(x,f,seed,B=2000):
    g=np.random.default_rng(seed); s=[f(x[g.integers(0,len(x),len(x))]) for _ in range(B)]; return np.percentile(s,[2.5,97.5])
def rates(m):
    with np.errstate(all='ignore'): l=np.log(m); return -np.diff(l,axis=1)/np.diff(W)*1000
S=[]; Q=collections.defaultdict(list); FL={}
for r in J:
    q,L,z=load(r); below=(L[:,:,0]<cl(L[:,:,2])**.1); share=100*below.mean(); g=np.random.default_rng(1); m=L.mean(1); sd=L.std(1,ddof=1)
    def fake(off):
        t=(cl(m[:,2])/off)**(1/300.); k=lambda i,w:off*t[:,None]**w+g.normal(0,1,(len(q),60))*sd[:,i][:,None]; return 100*(k(0,30)<cl(k(2,300))**.1).mean()
    S.append((r['chip'],r['run'],len(q),share,fake(1),fake(.99),fake(.98),fake(.95)))
    fl=np.nanmedian(z[:,1]); FL.setdefault(r['chip'],[]).append(fl)
    for i,n in enumerate(q): Q[r['chip'],n].append(np.r_[m[i],z[i]])
print('1 and 2. Share of copies under the line at 30 microseconds, in 100'); print(' chip             job  qubits  measured | steady  start 1% low  2% low  5% low')
for s in S: print(' %-15s %4s %5d %9.1f | %6.1f %9.1f %9.1f %8.1f'%s)
a=np.array([s[3:] for s in S]); print(' all 26 jobs: measured %.1f to %.1f, steady decay %.1f to %.1f, start 1%% low %.1f to %.1f, 2%% low %.1f to %.1f, 5%% low %.1f to %.1f'%tuple(np.c_[a.min(0),a.max(0)].ravel()))
print('\n3. Loss rate per 1000 microseconds, jobs averaged for each qubit; no starting reading in the last three columns'); print(' chip            qubits  0-30 (uses the start) | 30-100   100-300   300-600 | 30-100 over 100-300 (95%, two seeds)      over 300-600')
A=[]
for c in sorted({k[0] for k in Q}):
    for off in(1,0):
        n=[k[1] for k in Q if k[0]==c]; X=np.array([np.mean(Q[c,i],0) for i in n]); z=X[:,4:]; f=np.nan_to_num(np.median(z[:,1]))
        fl=np.c_[f*(1-np.exp(-W[None,:]/(-300/np.log(cl(X[:,2])))[:,None]))] if off else 0; M=X[:,:4]-fl; R=rates(M); k0=-np.log(np.clip(M[:,0],.01,None))/30*1000; ok=np.isfinite(R).all(1)
        ra=R[:,0]/R[:,1]; rb=R[:,0]/R[:,2]; md=lambda x:np.nanmedian(x)
        print(' %-15s %4d   %6.2f              | %6.2f   %6.2f   %6.2f | %.2f (%.2f to %.2f; %.2f to %.2f)  faster early %d, slower %d | %.2f (%.2f to %.2f) %s'%(c,len(n),np.nanmedian(k0),md(R[:,0]),md(R[:,1]),md(R[:,2]),md(ra),*boot(ra,md,0),*boot(ra,md,1),(ra>1).sum(),(ra<=1).sum(),md(rb),*boot(rb,md,0),'floor %.3f off, %d too faint at 600'%(f,(~ok).sum()) if off else 'floor left in'))
        if off: A+=[(c,i,x,y,k) for i,x,y,k in zip(n,ra,rb,k0/R[:,1])]
A=[x for x in A]; u=np.array([x[2] for x in A]); print(' all six chips: %d of %d qubits lost faster from 30 to 100 than from 100 to 300; middle ratio %.2f'%((u>1).sum(),len(u),np.nanmedian(u)))
u0=np.array([x[4] for x in A]); print(' first 30 (uses the start) over 100-300: middle %.2f, %d of %d faster'%(np.nanmedian(u0),(u0>1).sum(),len(u0)))
for c in sorted({x[0] for x in A}):
    v=sorted([x for x in A if x[0]==c and np.isfinite(x[2])],key=lambda x:-x[2]); print(' %-15s most: %s | least: %s'%(c,', '.join('q%d %.2f'%x[1:3] for x in v[:5]),', '.join('q%d %.2f'%x[1:3] for x in v[-5:])))

print('\n4. The same rates with no averaging: every copy of every job on its own (floor off), beside a steady decay with the same noise put through the same steps')
g=np.random.default_rng(2); T=[]
for r in J:
    q,L,z=load(r); f=np.nanmedian(np.array(FL[r['chip']])); m=L.mean(1); sd=L.std(1,ddof=1); fl=lambda l3:f*(1-np.exp(-W/(-300/np.log(cl(l3)))[...,None]))
    R=rates((L-fl(L[:,:,2])).reshape(-1,4)); x=(R[:,0]/R[:,1])
    t=cl(m[:,2]-f)**(1/300.); K=np.stack([t[:,None]**w+g.normal(0,1,(len(q),30))*sd[:,i][:,None] for i,w in enumerate(W)],-1).reshape(-1,4); P=rates(K); y=P[:,0]/P[:,1]
    T.append((r['chip'],r['run'],np.isfinite(x).sum(),100*np.mean(x[np.isfinite(x)]>1),np.nanmedian(x),100*np.mean(y[np.isfinite(y)]>1),np.nanmedian(y)))
print(' chip             job  copies  faster early, in 100  middle ratio | steady decay: faster early, in 100  middle ratio')
for t in T: print(' %-15s %4s %6d %12.1f %18.2f     | %12.1f %18.2f'%t)
b=np.array([t[3:] for t in T]); print(' all 26 jobs: faster early in %.1f to %.1f of 100, ratio %.2f to %.2f; steady decay %.1f to %.1f, ratio %.2f to %.2f'%tuple(np.c_[b.min(0),b.max(0)].ravel()))
