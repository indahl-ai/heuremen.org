# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,os,sys,re,glob,collections,multiprocessing as mp,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
import equation as E; true_looks=E.true_looks; L=E.L; P=E.P
RO=json.load(open(os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/reads/lookwide_roles_ibm_fez.json')))
E.CAT.append(dict(chips=['ibm_fez'],runs=[901,902,903],looked_at=RO['far'],clock_to_witness=RO['witness_of']))
wr=lambda x:(x+np.pi)%(2*np.pi)-np.pi
def one(a):
    chip,run=a
    try: o=true_looks.ours(chip,run); cp=set(true_looks.copies(chip,run))
    except Exception: return None
    e=[x for x in E.CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e or not e[0].get('clock_to_witness'): return None
    e=e[0]; z=np.load(f'{P}ibm_{chip}/run{run}_results.npz'); A={}
    for k in z.files:
        b,reg=k.split('__'); i=int(reg[1:])
        if b[0] in 'FTK' and (b not in A or i>A[b][0]): A[b]=(i,k)
    if any(k not in A for k in ('F0','F1','T0|X','T10|X','T20|X','T30|X')): return None
    F0,F1=z[A['F0'][1]],z[A['F1'][1]]; c0=F0.mean(0); d=F1.mean(0)-c0; sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2)
    def H(b):
        v=[(2*np.real((z[A[b+s][1]]-c0)*np.conj(d))/abs(d)**2-1) for s in ('|X','|Y')]; return v[0].mean(0)-1j*v[1].mean(0),v[0].var(0)/len(v[0])+v[1].var(0)/len(v[1])
    T0,_=H('T0'); WOF={int(k):v for k,v in e['clock_to_witness'].items()}
    W=[w for w in sorted(WOF) if abs(T0[w])>.15 and sep[w]>3 and sep[WOF[w]]>3 and w not in e['looked_at']]
    N=sorted({n:k for k,n in o.items() if k not in cp and f'K{k}|X' in A}.items())
    if len(W)<10 or not N: return None
    Kh={n:H(f'K{k}') for n,k in N}; Th={t:H(f'T{t}') for t in (10,20,30,60,120) if f'T{t}|X' in A}

    S=lambda h:np.mean((abs(h[0])**2-h[1])[W]); s0=S(H('T0')); ts=np.array(sorted(Th),float); y=np.array([np.sqrt(max(S(Th[int(t)])/s0,1e-5)) for t in ts])
    r=least_squares(lambda p:np.exp(-(ts/p[0])**p[1])-y,[60,1.1],bounds=([5,.4],[3000,3]),x_scale=[50,1]); pred={n:float(np.exp(-(n*L[chip]/r.x[0])**r.x[1])) for n in Kh}; seen={n:float(np.sqrt(max(S(Kh[n])/s0,0))) for n in Kh}

    early=[n for n in Kh if n<=6]; late=[n for n in Kh if n>=8 and n*L[chip]<=30.5]; turn=None
    if len(early)>=2 and late:
        ph=lambda h:np.angle(h[0][W]*np.conj(T0[W])); k1=min(early); s=ph(Kh[k1])/k1; prev=k1
        for n in sorted(early)[1:]: p=ph(Kh[n]); s=(s*n+wr(p-s*n))/n
        w0=s/L[chip]; u={0:np.zeros(len(W))}; rate=w0.copy(); last=0
        for t in (10,20,30): p=ph(Th[t]); u[t]=rate*t+wr(p-rate*t); rate=u[t]/t
        M=np.array([[t,t*t] for t in (10,20,30)],float); co=np.linalg.lstsq(M,np.array([u[t] for t in (10,20,30)]),rcond=None)[0]; idle=lambda n:co[0]*n*L[chip]+co[1]*(n*L[chip])**2
        tn={n:np.degrees(wr(ph(Kh[n])-idle(n))) for n in early+late}
        ea=np.array(early,float); kap=np.sum([n*tn[n] for n in early],0)/np.sum(ea**2)
        turn=dict(kappa=kap.tolist(),W=W,early=early,seen={n:tn[n].tolist() for n in early+late})
    return dict(chip=chip,run=run,time=dict(tau=r.x[0],b=r.x[1],pred=pred,seen=seen),turn=turn)
if __name__=='__main__':
    todo=[(f.split('/')[-2][4:],re.search(r'run(\d+)_',f).group(1)) for f in sorted(glob.glob(P+'*/run*_results.npz')) if f.split('/')[-2][4:] in L]
    with mp.Pool(6) as p: R=[r for r in p.map(one,todo,chunksize=4) if r]
    json.dump(R,open('turn_equation_rows.json','w'),default=float); g=lambda:np.random.default_rng(1)
    def ci(x): r=g(); return np.percentile([np.median(r.choice(x,len(x))) for _ in range(2000)],[2.5,97.5])
    print('TIME, waits only -> seen/predicted, median over runs [95% bootstrap over runs]')
    for c in L:
        v=[r for r in R if r['chip']==c]; out=[]
        for ns in ((4,),(8,9),(12,),(16,),(24,),(32,)):
            x=np.array([r['time']['seen'][n]/r['time']['pred'][n] for r in v for n in ns if n in r['time']['seen']][:]); out.append(f"N={ns[0]}: {np.median(x):.2f} [{ci(x)[0]:.2f}, {ci(x)[1]:.2f}] ({len(x)})" if len(x)>2 else f'N={ns[0]}: -')
        print(f'  {c:10s}','  '.join(out))
    print('TURN, kappa from N<=6 -> later N. slope = seen on predicted over neighbours (1 = equation holds); corr; medians in degrees')
    for c in L:
        v=[r for r in R if r['chip']==c and r['turn']]
        if not v: print(' ',c,'no readable runs'); continue
        by=collections.defaultdict(list)
        for r in v:
            k=np.array(r['turn']['kappa'])
            for n,s in r['turn']['seen'].items():
                n=int(n); s=np.array(s)
                if n<=6: continue
                pr=k*n; ok=abs(pr)<120; pr,s=pr[ok],s[ok]
                by[n].append((np.sum(pr*s)/np.sum(pr*pr),np.corrcoef(pr,s)[0,1],np.median(pr),np.median(s)))
        kk=np.array([np.median(r['turn']['kappa']) for r in v]); print(f'  {c:10s} runs {len(v)}, median kappa {np.median(kk):+.2f} deg/pulse',ci(kk).round(2))
        for n,x in sorted(by.items()):
            x=np.array(x); print(f'      N={n:2d} runs {len(x):2d}: slope {np.median(x[:,0]):.2f} [{ci(x[:,0])[0]:.2f}, {ci(x[:,0])[1]:.2f}], corr {np.median(x[:,1]):.2f}, predicted {np.median(x[:,2]):+.1f}, seen {np.median(x[:,3]):+.1f}')
