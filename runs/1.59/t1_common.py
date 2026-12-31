# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import collections,json,os,re,numpy as np
STATED={'kingston':2.18,'pittsburgh':2.18,'aachen':2.18,'fez':1.66}
RUNS={'kingston':[1191,1192,1193,1201,1202,1203,1211,1212,1213,1251,1252,1253,1261,1262,1263,1291,1292,1293],
      'pittsburgh':[1031,1032,1033,1271,1272,1273,1281,1282,1283],'fez':[1081,1082,1083],'aachen':[1091,1092]}
SCRIPT={**{r:'statedark' for r in (1191,1192,1193)},**{r:'spaced' for r in (1201,1202,1203)},**{r:'wirepaint' for r in (1211,1212,1213)},**{r:'clock81' for r in (1251,1252,1253)},
        **{r:'clock81b' for r in (1261,1262,1263)},**{r:'carriers' for r in (1291,1292,1293)},**{r:'floor' for r in (1031,1032,1033,1081,1082,1083,1091,1092)},**{r:'reach' for r in (1271,1272,1273)},**{r:'run group M' for r in (1281,1282,1283)}}
HELD={84,86,144}
class Data:
    def __init__(s,root):
        s.root=os.path.join(root,'parallax/out/qubit_fifth_run'); s.reads=os.path.join(s.root,'data/reads')
        s.nb=collections.defaultdict(set)
        for a,b in json.load(open(os.path.join(s.reads,'layout_156_family.json')))['edges']: s.nb[a].add(b); s.nb[b].add(a)
    def job(s,chip,run): return json.load(open(f'{s.root}/data/fire/ibm_{chip}/run{run}_job.json'))
    def roles(s,chip,run):
        k=SCRIPT[run]; p=f'{s.reads}/'+(f'floor_roles_ibm_{chip}.json' if k=='floor' else f'lookwide_roles_{k}_ibm_{chip}.json')
        return json.load(open(p)) if os.path.exists(p) else None
    def links(s,q,S):
        S=set(S);d=0;fr={q};seen={q}
        while fr:
            if fr&S: return d
            fr={v for u in fr for v in s.nb[u]}-seen; seen|=fr; d+=1
        return 99
    def patch(s,q):
        B=lambda m:(m%20//4,m//20//2)
        if q%20<16: return B(q)
        z={B(m) for m in s.nb[q]}; return z.pop() if len(z)==1 else None
    def load(s,chip,run): return Run(s,chip,run)
class Run:
    ""
    def __init__(s,D,chip,run):
        s.D=D;s.chip=chip;s.run=run; z=np.load(f'{D.root}/data/fire/ibm_{chip}/run{run}_results.npz',allow_pickle=False); A=collections.defaultdict(dict)
        for k in z.files: b,reg=k.rsplit('__',1); A[b][int(reg[1:])]=k
        s.nreg={b:max(v) for b,v in A.items()}; fin={b:np.asarray(z[v[max(v)]]) for b,v in A.items()}; s.A=A;s.z=z
        c0=fin['F0'].mean(0).astype(complex); d=fin['F1'].mean(0)-c0; w=np.conj(d)/np.abs(d)**2; s.nq=len(c0)
        s.sep=np.abs(d)/np.sqrt((np.abs(fin['F0']-c0)**2).mean(0)/2); s.lv={};s.va={}
        for b,x in fin.items(): p=np.real((x-c0)*w); s.lv[b]=p.mean(0); s.va[b]=p.var(0)/len(p)
        s.shots=len(fin['F0']); s.arms=sorted({b.split('|')[0] for b in fin if '|' in b})
        s.P={a:(s.lv[a+'|X']+s.lv[a+'|Y'])/2 for a in s.arms}; s.V={a:(s.va[a+'|X']+s.va[a+'|Y'])/4 for a in s.arms}
    def read(s,a):
        m=np.asarray(s.z[s.A[a+'|X'][1]]); return [q for q in range(s.nq) if np.abs(m[:,q]).sum()>0 and np.isfinite(m[:,q]).all()]
RULES=[(r'K(\d+)',('D0{0}','D{0}')),(r'KR(\d+)',('D0{0}',)),(r'S1(\d+)',('D1{0}',)),(r'SH(\d+)',('DH{0}',)),(r'G([01H])(\d+)',('E{0}{1}',)),(r'P(\w+?)L(\d+)',('P{0}D{1}',)),(r'S(\d)L(\d+)',('D{1}',)),(r'M(\d)L(\d+)',('M{0}D{1}',)),(r'(\w+?)(?:[A-Z]+[a-z0-9]*?)(\d+)',('{0}D{1}',))]
def pairs(R):
    ""
    o=[]
    for a in R.arms:
        k=R.nreg[a+'|X']-1
        if k<1: continue
        ref=None
        for pat,rf in RULES:
            m=re.fullmatch(pat,a)
            if not m or int(m.groups()[-1])!=k: continue
            ref=next((r.format(*m.groups()) for r in rf if r.format(*m.groups()) in R.arms and R.nreg[r.format(*m.groups())+'|X']==1),None)
            if ref: break
        if ref: o.append((a,ref,k))
    return o
