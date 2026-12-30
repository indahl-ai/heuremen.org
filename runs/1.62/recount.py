# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,sys,re
import numpy as np
from multiprocessing import Pool
R=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run'); SHUT={901,902,903}; HELD={84,86,144}
RUNS={'fez':[921,922,923,1081,1082,1083,1111,1112,1113],'kingston':[1051,1052,1053,1071,1072,1073,1101,1102,1103,1171,1172,1173,1191,1192,1193,1241,1242,1243],
'pittsburgh':[931,932,933,991,1001,1021,1022,1023,1031,1032,1033,1041,1042,1043,1044,1045,1046,1047,1048,1049,1061,1062,1063,1221,1222,1223],'aachen':[961,962,963,981,982,983,1011,1091,1092]}
LEN={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'aachen':2.18}
E=[tuple(e) for e in json.load(open(R+'/data/reads/layout_156_family.json'))['edges']]
NB={q:set() for q in range(156)}
for a,b in E:
    if a<156 and b<156: NB[a].add(b); NB[b].add(a)
def one(a):
    c,r=a; assert r not in SHUT
    f=f'{R}/data/fire/ibm_{c}/run{r}_results.npz'
    if not os.path.exists(f): return c,r,None,'no file'
    m=json.load(open(f.replace('_results.npz','_meta.json'))); z=np.load(f); keys=[x['key'] for x in m['circuits']]; nl={x['key']:x['n_looks'] for x in m['circuits']}; wait={x['key']:x['pre_waits_realized_us'][0] for x in m['circuits']}
    q=m['all_q']; last=lambda k: z[f'{k}__L{nl[k]}']
    c0=last('F0').mean(0); c1=last('F1').mean(0); d=c1-c0
    p=lambda k: (((last(k)-c0)*np.conj(d)).real/abs(d)**2).mean(0)
    T={}; K={}
    for k in keys:
        x=re.fullmatch(r'T(\d+)\|[XY]',k)
        if x: T.setdefault(float(wait[k]),[]).append(p(k))
        x=re.fullmatch(r'K([1234 69])\|[XY]',k)
        if x and x[1]!=' ': K.setdefault(int(x[1]),[]).append(p(k))
    kk=[k for k in keys if re.fullmatch(r'K\d\|[XY]',k)]
    if not kk or 0.0 not in T: return c,r,None,'no K or T arm'
    L1=z[kk[0]+'__L1']; rd={q[i] for i in range(len(q)) if np.isfinite(L1[:,i]).all() and np.abs(L1[:,i]).sum()>0}
    T0=np.min(T[0.0],0); T={t:np.mean(v,0) for t,v in T.items()}; K={k:np.mean(v,0) for k,v in K.items()}
    nb=[i for i in range(len(q)) if q[i] not in HELD and q[i] not in rd and T0[i]>.75]
    return c,r,dict(nb=[q[i] for i in nb],wired=[bool(NB[q[i]]&rd) for i in nb],T={t:v[nb] for t,v in T.items()},K={k:v[nb] for k,v in K.items()},nread=len(rd)),'ok'
def rows(c,x,top):
    ts=np.array(sorted(t for t in x['T'] if t<=top)); Y=np.log(np.clip([x['T'][t] for t in ts],.02,None)); s,b=np.polyfit(ts,Y,1); o=[]
    for k,v in x['K'].items():
        t=k*LEN[c]; plain=-s*t; extra=-(np.log(np.clip(v,.02,None))-(b+s*t))
        o+=[(q,w,e,pl,k) for q,w,e,pl in zip(x['nb'],x['wired'],extra,plain)]
    return o
def rng(rs,seed,B=4000):
    Q=sorted({(r[0]) for r in rs}); ix={q:i for i,q in enumerate(Q)}; e=np.zeros(len(Q)); p=np.zeros(len(Q))
    for r in rs: e[ix[r[0]]]+=r[2]; p[ix[r[0]]]+=r[3]
    g=np.random.default_rng(seed).integers(0,len(Q),(B,len(Q))); v=100*e[g].sum(1)/p[g].sum(1)
    return 100*e.sum()/p.sum(),np.percentile(v,[2.5,97.5]),len(Q),int((e>0).sum())
if __name__=='__main__':
    with Pool(6) as P: out=P.map(one,[(c,r) for c in RUNS for r in RUNS[c]],chunksize=1)
    for top,name in((60,'A, 0 to 60 us'),(30,'B, 0 to 30 us')):
        print('FIT',name); W=[]
        for c in RUNS:
            rs=[]; used=[]
            for cc,r,x,why in out:
                if cc!=c: continue
                if x is None:
                    if top==60: print('  left out',c,r,why)
                    continue
                if not x['K'] or not x['nb']: continue
                rs+=rows(c,x,top); used.append((r,len(x['nb']),sum(x['wired']),x['nread'],max(x['K'])))
            if top==60: print('  ',c,'(run, neighbors, wired to a read qubit, read qubits, most reads)',used)
            for s in(1,2):
                m,i,n,up=rng(rs,s); print(f'  {c:10s} extra {m:+.1f}% of plain [{i[0]:.1f}, {i[1]:.1f}] over {n} neighbors, {up} up, seed {s}')
            W+=[((c,)+(q,),w,e,pl,k) for q,w,e,pl,k in rs if w]
        W=[(a,w,e,p,k) for a,w,e,p,k in W]
        if W:
            for s in(1,2): m,i,n,up=rng(W,s); print(f'  wired straight to a read qubit: {m:+.1f}% [{i[0]:.1f}, {i[1]:.1f}] over {n}, {up} up, seed {s}')
