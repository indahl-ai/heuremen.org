# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json, os, math
import numpy as np
exec(open(os.path.expanduser('~/work/second check/turns/turns.py')).read().split('def ev(')[0])
R=os.path.expanduser('~/repo/arxiv_one_readout/'); g=np.random.default_rng(591)
RUNS=[('fez 21 Oct','fez','deciding_runs/{}_excitation_ibm_fez'),('kingston 21 Oct','kingston','deciding_runs/{}_excitation_ibm_kingston'),
      ('kingston 22 Oct','kingston','excitation_kingston/{}_excitation_ibm_kingston'),('marrakesh 21 Oct','marrakesh','deciding_runs/{}_excitation_ibm_marrakesh')]
BLANK={'marrakesh':{111,113,115,119}}; HOLD={84,86}
def bits(a,n): return np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:n]
def partner(q):
    k=q%20
    return None if k>=16 else q+4 if k%8<4 else q-4
tot=[]
for name,chip,path in RUNS:
    j=json.load(open(R+path.format('job')+'.json')); i=j.get('info',j); meta=i.get('meta') or j['meta']; z=np.load(R+path.format('raw')+'.npz')
    E=list(i['E']); S=list(i['S']); nQ=len(S)
    import glob
    props=glob.glob(R+os.path.dirname(path)+f'/*properties*ibm_{chip}*.json') or glob.glob(os.path.expanduser(f'~/repo/heuremen.org/experiments/2026-10-21-control-run/backend_properties_ibm_{chip}.json'))
    xy=plan(json.load(open(props[0])))
    C={'M':[],'D':[]}
    for k,m in enumerate(meta):
        if m['N']!=8 or m['mode'] not in ('M1','D1'): continue
        ax=int(m['setting']=='YY'); y=1-2.0*bits(z[f'fin_{k}'],nQ)
        L=None
        if m['mode']=='M1': L=sum(bits(z[f'm{t}_{k}'],len(E)).astype(np.int8) for t in range(8))
        C[m['mode'][0]].append((ax,L,y))
    def arrow(mode):
        v=[np.concatenate([y for a,_,y in C[mode] if a==ax]) for ax in (0,1)]
        x,yy=v[0].mean(0),v[1].mean(0); e=np.sqrt((1-x**2)/len(v[0])+(1-yy**2)/len(v[1]))/np.sqrt(2)
        return np.sqrt(np.maximum(x**2+yy**2-2*e**2,0)),e
    dl,de=arrow('D'); ll,le=arrow('M')
    X=[np.concatenate([y for a,_,y in C['M'] if a==ax]) for ax in (0,1)]
    N=[np.concatenate([L for a,L,_ in C['M'] if a==ax]) for ax in (0,1)]
    half=[g.permutation(len(x))%2 for x in X]; blk=[np.arange(len(x))//200 for x in X]
    def deal(ax): return np.lexsort((g.random(len(blk[ax])),blk[ax]))
    perms=[[deal(0),deal(1)] for _ in range(8)]
    def one_hot(v): return np.stack([v==c for c in range(1,9)],1).astype(float)
    def gain(q,sorters,perm=None):
        col=S.index(q); ids=[E.index(e) for e in sorters]; tot_=0; var=0
        G=[]
        for ax in (0,1):
            n=N[ax] if perm is None else N[ax][perm[ax]]
            G.append(np.concatenate([np.ones((len(n),1))]+[one_hot(n[:,e]) for e in ids],1))
        for h in (0,1):
            W=[]; base=[]
            for ax in (0,1):
                k=half[ax]!=h; A=G[ax][k]; y=X[ax][k,col]; M=A.T@A; M[np.arange(1,len(M)),np.arange(1,len(M))]+=20
                W.append(np.linalg.solve(M,A.T@y)); base.append(y.mean())
            th0=math.atan2(base[1],base[0])
            for ax in (0,1):
                k=half[ax]==h; A=G[ax][k]; px=A@W[0]; py=A@W[1]; r=np.maximum(np.hypot(px,py),1e-9)
                u=(px/r-math.cos(th0)) if ax==0 else (py/r-math.sin(th0))
                v=X[ax][k,col]*u; tot_+=v.mean()/2; var+=v.var()/len(v)/4
        return tot_, math.sqrt(var)
    def cleaned(q,sorters):
        if not sorters: return 0.0,0.0
        a,e=gain(q,sorters); zz=[gain(q,sorters,p)[0] for p in perms]; return a-float(np.mean(zz)), e
    lit=[e for e in E if e not in HOLD]
    nb=[q for q in S if q not in HOLD and q not in BLANK.get(chip,())]
    lost={q:(dl[S.index(q)]-ll[S.index(q)], math.hypot(de[S.index(q)],le[S.index(q)])) for q in nb}
    big=[q for q in sorted(nb,key=lambda q:-lost[q][0]) if lost[q][0]>.1]
    pairs=[(q,partner(q)) for q in nb if partner(q) in lit]
    PG={q:cleaned(q,[p]) for q,p in pairs}
    ok=[(q,p) for q,p in pairs if PG[q][0]>=3*PG[q][1]]
    print(f'\n== {name}: {len(E)} pulsed, {len(nb)} neighbors read | partner pairs {len(pairs)}, partner gives back past 3 errors {len(ok)}, past 2 errors {sum(PG[q][0]>=2*PG[q][1] for q,p in pairs)}, under -3 errors {sum(PG[q][0]<=-3*PG[q][1] for q,p in pairs)}; sum of partner gains {sum(v[0] for v in PG.values()):+.3f}')
    print('   partners by name, gain (errors): '+' '.join(f'q{q}<q{p} {PG[q][0]:+.4f}({PG[q][0]/PG[q][1]:+.1f})' for q,p in sorted(pairs,key=lambda t:-PG[t[0]][0]/PG[t[0]][1])))
    print(f'   neighbors that lost over 0.1: {len(big)}')
    xy_=xy
    for q in big:
        t=[e for e in lit if math.dist(xy_[q],xy_[e])<=1.01]; p=partner(q); p=p if p in lit else None
        a=cleaned(q,t); b=cleaned(q,sorted(set(t+([p] if p is not None else [])))); c=cleaned(q,lit)
        print(f'   q{q} dark {dl[S.index(q)]:.3f} lit {ll[S.index(q)]:.3f} lost {lost[q][0]:+.3f}({lost[q][0]/lost[q][1]:.0f}) | back: touching {t} {a[0]:+.3f}({a[1]:.3f}) | with partner {p} {b[0]:+.3f} | all pulsed {c[0]:+.3f}({c[1]:.3f})')
        tot.append((name,q,lost[q][0],a[0],b[0],c[0]))
    t1=[cleaned(q,[e for e in lit if math.dist(xy_[q],xy_[e])<=1.01]) for q in nb]
    w=[(q,v) for q,v in zip(nb,t1) if v[1]>0 and v[0]>=3*v[1]]
    print('   ALL neighbors, touching lights give back past 3 errors: '+(' '.join(f'q{q} {v[0]:+.3f}' for q,v in w) or 'none'))
a=np.array([t[2:] for t in tot]); print(f'\nTOTAL over the four runs: {len(tot)} times a neighbor lost over 0.1, {a[:,0].sum():.2f} lost in all | back: touching {a[:,1].sum():+.2f}, with partner {a[:,2].sum():+.2f}, all pulsed {a[:,3].sum():+.2f}')
print('largest single giveback among them: '+', '.join(f'{t[0]} q{t[1]} lost {t[2]:.3f} back {max(t[3:]):.3f}' for t in sorted(tot,key=lambda t:-max(t[3:]))[:6]))
