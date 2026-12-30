# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,glob,os,re,sys,numpy as np,collections,warnings
warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.expanduser('~/repo/checks/tools')); import true_looks
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/')
CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
L={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'phoenix':1.94,'marrakesh':2.684,'aachen':2.18}
rows=[]; drops=collections.Counter()
for f in sorted(glob.glob(P+'*/run*_results.npz')):
    chip=f.split('/')[-2].replace('ibm_',''); run=re.search(r'run(\d+)_',f).group(1)
    if chip not in L: continue
    try: o=true_looks.ours(chip,run); cp=set(true_looks.copies(chip,run))
    except Exception: drops['no meta']+=1; continue
    lab={k:v for k,v in o.items() if k not in cp}
    if not lab: continue
    e=[x for x in CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e or not e[0].get('clock_to_witness'): drops['no catalog roles']+=1; continue
    e=e[0]; z=np.load(f); A={}
    for k in z.files:
        b,reg=k.split('__'); A.setdefault(b,{})[reg]=np.asarray(z[k]).astype(complex)
    A={b:v[sorted(v,key=lambda x:int(x[1:]))[-1]] for b,v in A.items()}
    if 'F0' not in A or 'T0|X' not in A: drops['no F0/T0']+=1; continue
    c0=A['F0'].mean(0); dd=A['F1'].mean(0)-c0; sep=np.abs(dd)/np.sqrt((np.abs(A['F0']-c0)**2).mean(0)/2)
    lv={k:(np.real((v-c0)*np.conj(dd))/np.abs(dd)**2).mean(0) for k,v in A.items()}
    H=lambda a:(2*lv[a+'|X']-1)-1j*(2*lv[a+'|Y']-1); T0=H('T0'); WOF={int(k):v for k,v in e['clock_to_witness'].items()}
    W=[w for w in sorted(WOF) if abs(T0[w])>0.15 and sep[w]>3 and sep[WOF[w]]>3 and w not in e['looked_at']]
    if len(W)<5: drops['fewer than 5 clocks']+=1; continue
    ts=np.array([t for t in [0,10,20,30,60,120] if ('T%d|X'%t) in A],float)
    if len(ts)<3: drops['idle arms missing']+=1; continue
    ci=np.array([np.median(np.abs(H('T%d'%int(t))[W]/T0[W])) for t in ts])

    P={'marrakesh':1.0784,'kingston':1.0561,'pittsburgh':1.0112,'fez':1.0282,'boston':1.0593,'phoenix':1.0535,'aachen':1.0413}
    for k,n in lab.items():
        if n not in (9,32) or 'K%d|X'%k not in A: continue
        t=n*L[chip]*P[chip]
        adj=collections.defaultdict(set)
        for a_,b_ in e.get('edges',[]): adj[a_].add(b_); adj[b_].add(a_)
        la=set(e['looked_at'])
        per=[]; kinds=[]
        for w in W:
            cw=np.array([abs(H('T%d'%int(tt))[w]/T0[w]) for tt in ts])
            idle=np.exp(np.interp(t,ts,np.log(np.maximum(cw,1e-3))))
            if idle<0.15: continue
            per.append(abs(H('K%d'%k)[w]/T0[w])/idle)
            n1=adj[w]&la; n2=set().union(*[adj[x] for x in adj[w]]) & la if adj[w] else set()
            kinds.append('blind' if not n1 and not n2 else 'near')
        if per: rows.append(dict(chip=chip,run=run,n=n,per=per,kinds=kinds))
print('runs read %d'%len({(r['chip'],r['run']) for r in rows}))
rng=np.random.default_rng(20261220)
print('chip       | k=9 per-clock: median [95% boot over runs of run-medians] share<0.85 | k=32 per-clock: median [..] share<0.85 | runs32')
for c in sorted({r['chip'] for r in rows}):
    out=[]
    for n in (9,32):
        rr=[r for r in rows if r['chip']==c and r['n']==n]
        if not rr: out.append('   -   '); continue
        allv=np.concatenate([r['per'] for r in rr]); rm=[np.median(r['per']) for r in rr]
        b=[np.median(rng.choice(rm,len(rm))) for _ in range(5000)]; lo,hi=np.percentile(b,[2.5,97.5])
        out.append('%.3f [%.3f,%.3f] %.2f'%(np.median(rm),lo,hi,np.mean(allv<0.85)))
    print('%-10s | %s | %s | %d'%(c,out[0],out[1],len([r for r in rows if r['chip']==c and r['n']==32])))

print('\nH10: FAR ("blind": no looked bit within two couplings) vs NEAR clocks, clock by clock, median of per-run medians [95% boot over runs]')
for c in sorted({r['chip'] for r in rows}):
    out=[]
    for n in (9,32):
        for kd in ('blind','near'):
            rm=[np.median([p for p,k in zip(r['per'],r['kinds']) if k==kd]) for r in rows if r['chip']==c and r['n']==n and any(k==kd for k in r['kinds'])]
            if not rm: out.append('%s k%d  -'%(kd,n)); continue
            b=[np.median(rng.choice(rm,len(rm))) for _ in range(5000)]; lo,hi=np.percentile(b,[2.5,97.5])
            out.append('%s k%d %.3f [%.3f,%.3f] n%d'%(kd,n,np.median(rm),lo,hi,len(rm)))
    print('%-10s | %s'%(c,' | '.join(out)))
