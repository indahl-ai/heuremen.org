# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,os,sys,re,glob,multiprocessing as mp,collections,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
sys.path.insert(0,os.path.expanduser('~/repo/checks/tools')); import true_looks
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/'); CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
L={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'phoenix':1.94,'marrakesh':2.684,'aachen':2.18}
M={'none':0,'steady':1,'building':1,'sponge':2}
def extra(m,q,K): return 0*K if m=='none' else q[0]*K if m=='steady' else q[0]*K**2 if m=='building' else q[0]*np.maximum(0,K-q[1])
def one(a):
    chip,run=a
    try: o=true_looks.ours(chip,run); cp=set(true_looks.copies(chip,run))
    except Exception: return None
    e=[x for x in CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e or not e[0].get('clock_to_witness') or max([n for k,n in o.items() if k not in cp] or [0])<24: return None
    e=e[0]; z=np.load(f'{P}ibm_{chip}/run{run}_results.npz'); A={}
    for k in z.files:
        b,reg=k.split('__'); i=int(reg[1:])
        if b[0] in 'FTK' and (b not in A or i>A[b][0]): A[b]=(i,k)
    if 'F0' not in A or 'T0|X' not in A: return None
    F0,F1=z[A['F0'][1]],z[A['F1'][1]]; c0=F0.mean(0); d=F1.mean(0)-c0; sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2)
    pr=lambda b:2*np.real((z[A[b][1]]-c0)*np.conj(d))/abs(d)**2-1
    X0,Y0=pr('T0|X').mean(0),pr('T0|Y').mean(0); WOF={int(k):v for k,v in e['clock_to_witness'].items()}
    W=[w for w in sorted(WOF) if np.hypot(X0[w],Y0[w])>.15 and sep[w]>3 and sep[WOF[w]]>3 and w not in e['looked_at']]
    if len(W)<10: return None
    g=np.random.default_rng(int(run))
    def S(x,y): return np.mean(x.mean(0)**2-x.var(0)/len(x)+y.mean(0)**2-y.var(0)/len(y))
    def val(b):
        x,y=pr(b+'|X')[:,W],pr(b+'|Y')[:,W]; s=S(x,y); bs=[]
        for _ in range(40):
            i,j=g.integers(0,len(x),len(x)),g.integers(0,len(y),len(y)); u,v=x[i],y[j]; bs.append(S(u,v)-(x.var(0).mean()/len(x)+y.var(0).mean()/len(y)))
        return s,np.std(bs)
    s0,_=val('T0'); pts=[]
    for b in sorted({k.split('|')[0] for k in A if '|X' in k and k.replace('|X','|Y') in A}):
        kind,n=b[0],int(re.sub(r'\D','',b) or -1)
        if b=='T0' or not re.fullmatch(r'[TK]\d+',b): continue
        if kind=='K':
            if n in cp or n not in o: continue
            n=o[n]
        s,es=val(b)
        if s<=3*es: continue
        pts.append((kind,n,.5*np.log(s/s0),max(.5*es/s,0)))
    T=[p for p in pts if p[0]=='T']; K=[p for p in pts if p[0]=='K']
    if len(T)<4 or max([p[1] for p in K] or [0])<24: return None
    kk=np.array([p[0]=='K' for p in pts]); n=np.array([p[1] for p in pts],float); y=np.array([p[2] for p in pts]); er=np.hypot([p[3] for p in pts],.02); t=np.where(kk,n*L[chip],n); out={}
    for m,np_ in M.items():
        best=None
        for k0 in ((6,14,22,28,40,60) if m=='sponge' else (0,)):
            q0={'none':[],'steady':[.003],'building':[1e-4],'sponge':[.02,k0]}[m]
            f=lambda p:(-(t/p[0])**p[1]-np.where(kk,extra(m,p[2:],n),0)-y)/er
            r=least_squares(f,[80,1.2]+q0,bounds=([5,.4]+[-1]*min(np_,1)+[0]*(np_-1 if np_>1 else 0),[3000,3]+[1]*min(np_,1)+[120]*(np_-1 if np_>1 else 0)),x_scale=[50,1]+[.01]*min(np_,1)+[10]*(np_-1 if np_>1 else 0))
            if best is None or r.cost<best.cost: best=r
        out[m]=(2*best.cost,2*best.cost+2*(2+np_),[float(v) for v in best.x],len(y)-2-np_)
    return dict(chip=chip,run=run,n=len(set(e['looked_at'])),Kmax=int(n[kk].max()),fit=out,pts=[(p[0],p[1],float(p[2]),float(p[3])) for p in pts])
if __name__=='__main__':
    todo=[(f.split('/')[-2][4:],re.search(r'run(\d+)_',f).group(1)) for f in sorted(glob.glob(P+'*/run*_results.npz')) if f.split('/')[-2][4:] in L]
    with mp.Pool(6) as p: R=[r for r in p.map(one,todo,chunksize=2) if r]
    json.dump(R,open('look_up_jumps/equation_rows.json','w'))
    for c in L:
        v=[r for r in R if r['chip']==c]
        if not v: continue
        a={m:sum(r['fit'][m][1] for r in v) for m in M}; b=min(a.values()); w=collections.Counter(min(M,key=lambda m:r['fit'][m][1]) for r in v)
        print(f"{c:10s} runs {len(v):2d} | AIC above best: "+'  '.join(f'{m} {a[m]-b:.0f}' for m in M)+f" | best per run {dict(w)} | chi2/dof "+' '.join(f"{m} {sum(r['fit'][m][0] for r in v)/sum(r['fit'][m][3] for r in v):.1f}" for m in M))
        for q in sorted({(r['n'],r['Kmax']) for r in v}):
            s=[r['fit']['sponge'][2] for r in v if (r['n'],r['Kmax'])==q]; print(f"      hit at once {q[0]}, up to {q[1]} pulses, {len(s)} runs: sponge onset K0 {sorted(round(x[3],1) for x in s)}, spill per pulse {sorted(round(x[2],3) for x in s)}")
