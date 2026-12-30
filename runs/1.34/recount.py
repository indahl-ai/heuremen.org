# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,re,numpy as np
B=os.path.expanduser('~/repo/heuremen.org/experiments/'); g=np.random.default_rng(7); rm=lambda x:float(np.sqrt(np.mean(x**2)))
X={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{84,86,144,13,15,111,113,115,119},'pittsburgh':{84,86,144}}
bit=lambda a,k:(a[:,a.shape[1]-1-k//8]>>(k%8))&1
def cols(a,S):
    assert a.shape[1] in (15,20) and len(S)==117,(a.shape,len(S)); return range(117) if a.shape[1]==15 else [int(q) for q in S]
def load(d,j,r,chips,Ns,ok,arm='M'):
    nm=[];M=[];D=[];sh=set()
    for c in chips:
        J=json.load(open(B+d+j%c)); z=np.load(B+d+r%c); i=J.get('info',J); S=J.get('S') or i['S']; me=J.get('meta') or i['meta']; H={}
        for md in'MD':
            for N in Ns:
                v=[]
                for ax in'XY':
                    a=np.concatenate([z['fin_%d'%q] for q,m in enumerate(me) if m['mode']==(arm if md=='M' else 'D') and m['N']==N and (m.get('setting') or m['quad'])[0]==ax and ok(m)]); sh.add(len(a)); v.append(np.array([(1.-2*bit(a,k)).mean() for k in cols(a,S)]))
                H[md,N]=abs(v[0]+1j*v[1])
        nm+=[(c,int(q)) for q in S]; M.append(np.array([H['M',N] for N in Ns]).T); D.append(np.array([H['D',N] for N in Ns]).T)
    print('\n#####',d,'neighbors',len(nm),'counts',Ns,'shots a setting',sorted(sh)); return nm,np.vstack(M),np.vstack(D),1/np.sqrt(min(sh))
def fit(M,D,N,e,how):
    L=-np.log(np.maximum(M/D,1e-3)); w=1/((e/M)**2+(e/D)**2) if 'shot' in how else np.ones_like(L); c=(L/N).mean(1) if 'mean' in how else (w*L*N).sum(1)/(w*N*N).sum(1); return np.maximum(c,0) if 'floor' in how else c
def loo(M,D,N,e,how): return np.array([np.exp(-fit(np.delete(M,j,1),np.delete(D,j,1),np.delete(N,j),e,how)*N[j]) for j in range(len(N))]).T
HOW=['even','even floor','mean','shot','shot floor']
def score(t,nm,M,D,N,e):
    N=np.array(N,float); R=M/D
    for lab,k in(('every seat in',np.ones(len(nm),bool)),('set-aside out',np.array([q not in X[c] for c,q in nm]))):
        m,d=M[k],D[k]; W=lambda p:rm((m-p*d)/(e*np.sqrt(1+p*p))); one=np.ones_like(m); print(f'{t} | {lab} {k.sum()} | no loss: ratio {rm(m/d-1):.4f} signal {rm(m-d):.4f} in errors {W(one):.3f}')
        for h in HOW: p=loo(m,d,N,e,h); print(f'     loss, {h:11s}: ratio {rm(m/d-p):.4f} signal {rm(m-p*d):.4f} in errors {W(p):.3f}')
    p=loo(M,D,N,e,'even'); a=((R-1)**2).sum(1); b=((R-p)**2).sum(1); o=np.argsort(-(b-a)); print('  who carries the gap (ratio miss squared, loss less no loss; total %.2f):'%(b-a).sum(),[(nm[i],round(float((b-a)[i]),2),'R',R[i].round(2).tolist(),'wait',D[i].round(3).tolist()) for i in o[:5]])
    for cut in(1,2,3,5,10): k=np.ones(len(nm),bool); k[o[:cut]]=0; print(f'    without the {cut} biggest: no loss {rm(R[k]-1):.4f} loss {rm(R[k]-p[k]):.4f}')
    y=np.array([rm(M[i]-p[i]*D[i])<rm(M[i]-D[i]) for i in range(len(nm))]); f=D.min(1)<5*e; k=~f; print(f'    neighbors better with loss {y.sum()} of {len(y)} | wait under 5 errors somewhere: {f.sum()} | the rest: ratio no loss {rm(R[k]-1):.4f} loss {rm(R[k]-p[k]):.4f}; signal {rm(M[k]-D[k]):.4f} {rm(M[k]-p[k]*D[k]):.4f}')
    c=fit(M,D,N,e,'shot'); T0=D; print('    planted, signal gap (no loss less loss; above 0 = loss wins), middle and 95% of 300:')
    for nm_,cc in(('no loss',0*c),('fitted loss',np.maximum(c,0)),('1% a pulse',0*c+.01)):
        v=[];u=[]
        for _ in range(300):
            n=lambda:e*(g.normal(size=D.shape)+1j*g.normal(size=D.shape)); m=abs(T0*np.exp(-cc[:,None]*N)+n()); d=abs(T0+n()); q=loo(m,d,N,e,'shot'); v.append(rm(m-d)-rm(m-q*d)); u.append(rm(m/d-1)-rm(m/d-loo(m,d,N,e,'even')))
        print(f'      {nm_}: signal {np.median(v):+.4f} {np.percentile(v,[2.5,97.5]).round(4)} | ratio {np.median(u):+.4f} {np.percentile(u,[2.5,97.5]).round(3)}')
    q=loo(M,D,N,e,'shot'); print(f'      real: signal {rm(M-D)-rm(M-q*D):+.4f} | ratio {rm(R-1)-rm(R-p):+.4f}')
    bs=g.integers(0,len(nm),(4000,len(nm))); print('      real signal gap, neighbors redrawn 95%',np.percentile([rm((M-D)[i])-rm((M-q*D)[i]) for i in bs],[2.5,97.5]).round(4)); return c
IB=('fez','kingston','marrakesh')
n1,M1,D1,e1=load('2026-10-21-control-run/','job_ibm_%s.json','raw_ibm_%s.npz',IB,[2,4,8],lambda m:m['arm']=='S'); c=score('21 Oct control',n1,M1,D1,[2,4,8],e1)
for arm in('M0','M1'): n2,M2,D2,e2=load('2026-10-21-readout-vs-idle/','job_ibm_%s.json','raw_ibm_%s.npz',IB+('pittsburgh',),[2,4,8,16],lambda m:True,arm); score('21 Oct readout against wait, arm '+arm,n2,M2,D2,[2,4,8,16],e2)
n3,M3,D3,e3=load('2026-10-22-dd-run/','job_dd_ibm_%s.json','raw_dd_ibm_%s.npz',IB,[2,4,8,16],lambda m:m['dd']=='off'); assert n3==n1
print('NEXT DAY, loss rate from 21 Oct, nothing refitted'); N=np.array([2,4,8,16.]); K=np.array([q not in X[a] for a,q in n1])
for h in HOW:
    cc=fit(M1,D1,np.array([2,4,8.]),e1,h); p=np.exp(-cc[:,None]*N)
    for lab,k in(('every seat in',K|True),('set-aside out',K)): print(f'  {h:11s} {lab} | signal no loss {[round(rm((M3-D3)[k,j]),4) for j in range(4)]} loss {[round(rm((M3-p*D3)[k,j]),4) for j in range(4)]} | ratio all {rm((M3/D3)[k]-1):.4f} {rm((M3/D3)[k]-p[k]):.4f}')
dd=[(rm((M3-D3)[i])-rm((M3-np.exp(-fit(M1,D1,np.array([2,4,8.]),e1,'shot')[:,None]*N)*D3)[i])) for i in g.integers(0,len(n1),(4000,len(n1)))]; print('  next day signal gap (above 0 = loss wins), neighbors redrawn',np.percentile(dd,[2.5,50,97.5]).round(4))

R1,R3=M1/D1,M3/D3; c1=fit(M1,D1,np.array([2,4,8.]),e1,'shot'); c3=fit(M3,D3,N,e3,'shot'); rk=lambda v:np.argsort(np.argsort(v)); print('  loss rate a pulse, percent, middle: 21 Oct %.2f, 22 Oct %.2f | rank match between days %.2f'%(100*np.median(c1),100*np.median(c3),np.corrcoef(rk(c1),rk(c3))[0,1]))
for lo in(0,.005,.01,.02): k=c1>lo; print(f'    21 Oct rate over {100*lo:.1f}%: {k.sum()} neighbors, 22 Oct middle rate {100*np.median(c3[k]):.2f}%, kept after 16 {np.median(R3[k,3]):.3f}, better with loss {sum(rm(M3[i]-np.exp(-c1[i]*N)*D3[i])<rm(M3[i]-D3[i]) for i in np.where(k)[0])}')
p=np.exp(-fit(M1,D1,np.array([2,4,8.]),e1,'shot floor')[:,None]*N); v=[rm((M3-D3)[i])-rm((M3-p*D3)[i]) for i in g.integers(0,len(n1),(4000,len(n1)))]; print('  next day signal gap with the rate floored at zero (a pulse cannot add signal), neighbors redrawn',np.percentile(v,[2.5,50,97.5]).round(4))
