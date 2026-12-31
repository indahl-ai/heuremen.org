# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,glob,os,re,sys,collections,numpy as np
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/'); sys.path.insert(0,os.path.expanduser('~/repo/checks/tools')); import true_looks
L={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'phoenix':1.94,'marrakesh':2.684,'aachen':2.18}
SX={'marrakesh':1.0784,'kingston':1.0561,'pittsburgh':1.0112,'fez':1.0282,'boston':1.0593,'phoenix':1.0535,'aachen':1.0413}
CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
def fill(t,ts,c):
    y=np.log(np.maximum(c,1e-4)); h=int(np.clip(np.searchsorted(ts,t),1,len(ts)-1)); l=h-1; x=[l-1 if l else h+1,l,h]; f=np.clip((t-ts[l])/(ts[h]-ts[l]),0,1)
    return [np.exp(y[l]+f*(y[h]-y[l])),np.exp(sum(y[n]*np.prod([(t-ts[m])/(ts[n]-ts[m]) for m in x if m!=n]) for n in x)),c[l]+f*(c[h]-c[l])]
R=[]
for f in sorted(glob.glob(P+'*/run*_results.npz')):
    chip=f.split('/')[-2].replace('ibm_',''); run=re.search(r'run(\d+)_',f).group(1)
    if chip not in L: continue
    try: o=true_looks.ours(chip,run); cp=set(true_looks.copies(chip,run))
    except Exception: continue
    lab={k:v for k,v in o.items() if k not in cp and v in(9,16,24,32)}; e=[x for x in CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not lab or not e: continue
    z=np.load(f); A={}
    for k in z.files: b,g=k.split('__'); A.setdefault(b,{})[g]=z[k]
    A={b:np.asarray(v[sorted(v,key=lambda x:int(x[1:]))[-1]]).astype(complex) for b,v in A.items()}
    if not all(x in A for x in('F0','F1','T0|X','T0|Y')): continue
    c0=A['F0'].mean(0); d=A['F1'].mean(0)-c0; keep=np.array([q for q in range(len(c0)) if q not in set(e[0]['looked_at']) and abs(d[q])>0])
    def sig(a):
        s=0
        for q in 'XY':
            v=np.real((A[a+'|'+q][:,keep]-c0[keep])*np.conj(d[keep]))/np.abs(d[keep])**2*2-1; s=s+v.mean(0)**2-v.var(0)/len(v)
        return s
    ts=np.array([t for t in(0,10,20,30,60,120) if 'T%d|X'%t in A and 'T%d|Y'%t in A],float)
    if len(ts)<4: continue
    sep=np.abs(d[keep])/np.sqrt((np.abs(A['F0'][:,keep]-c0[keep])**2).mean(0)/2); W={t:sig('T%d'%t) for t in ts}
    for k,n in lab.items():
        if 'K%d|X'%k not in A or 'K%d|Y'%k not in A: continue
        K=sig('K%d'%k)
        for cut in(0,3):
            u=sep>cut; w=np.array([np.sqrt(max(W[t][u].mean(),1e-8)) for t in ts]); kk=np.sqrt(max(K[u].mean(),1e-8))
            R.append((chip,run,n,cut,u.sum(),[kk/x for x in fill(n*L[chip],ts,w)],[kk/x for x in fill(n*L[chip]*SX[chip],ts,w)]))
def show(x,seed=0):
    x=np.array(x); g=np.random.default_rng(seed); b=np.median(x[g.integers(0,len(x),(4000,len(x)))],1); return '%.3f (%.3f to %.3f)'%(np.median(x),*np.percentile(b,[2.5,97.5]))
for cut in(0,3):
    print('\n%s'%('EVERY NEIGHBOR IN' if not cut else 'ONLY NEIGHBORS WITH 0 AND 1 THREE WIDTHS APART')); print(' N  chip        runs qubits | stated length: log-straight, curve, straight (middle over runs, 95%) | runs below the wait on the curve | with the stretch, curve')
    for n in(9,16,24,32):
        for c in L:
            r=[x for x in R if x[0]==c and x[2]==n and x[3]==cut]
            if r: print(' %-2d %-11s %3d %6d | %s | %s | %s | %2d of %2d | %s'%(n,c,len(r),sum(x[4] for x in r),*[show([x[5][j] for x in r]) for j in range(3)],sum(x[5][1]<1 for x in r),len(r),show([x[6][1] for x in r])))
        r=[x for x in R if x[2]==n and x[3]==cut and x[0]!='phoenix']; print(' %-2d all six: %d of %d runs below the wait on the curve, %d straight in the log, %d straight; with the stretch %d'%(n,sum(x[5][1]<1 for x in r),len(r),sum(x[5][0]<1 for x in r),sum(x[5][2]<1 for x in r),sum(x[6][1]<1 for x in r)))
