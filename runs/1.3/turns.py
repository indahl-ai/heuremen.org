# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json, os, itertools, math
import numpy as np
E=os.path.expanduser('~/repo/heuremen.org/experiments/'); HELD={84,86}; g=np.random.default_rng(6)
JOBS=[('21 Oct','2026-10-21-control-run',c) for c in('kingston','marrakesh','fez')]+[('22 Oct','2026-10-22-dose-repeat','fez')]
def plan(p):
    cz={tuple(sorted(x['qubits'])) for x in p['gates'] if x['gate']=='cz'}; xy={q:(q%20,2*(q//20)) for q in range(156) if q%20<16}
    for q in range(156):
        if q%20>=16:
            n=[(set(e)-{q}).pop() for e in cz if q in e]; xs={xy[k][0] for k in n if k in xy}; assert len(xs)==1,(q,n); xy[q]=(xs.pop(),2*(q//20)+1)
    return xy
def ev(a,nq):
    b=np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:nq].astype(float); return 1-2*b.mean(0),len(a)
def turns(folder,chip,arm,K):
    d=E+folder+'/'; j=json.load(open(d+f'job_ibm_{chip}.json')); z=np.load(d+f'raw_ibm_{chip}.npz'); S=j['S']; nq=len(S); out=[]
    for cp in((0,),(1,),(0,1)):
        ph=0;v=0
        for mode,s in(('M',1),('D',-1)):
            r={}
            for st in('XX','YY'):
                ix=[i for i,m in enumerate(j['meta']) if m['arm']==arm and m.get('K')==K and m['mode']==mode and m['setting']==st and m['N']==8 and m['copy'] in cp]; assert len(ix)==len(cp),(arm,K,mode,st,ix)
                r[st]=ev(np.concatenate([z[f'fin_{i}'] for i in ix]),nq)
            (x,n),(y,_)=r['XX'],r['YY']; R=x*x+y*y; ph=ph+s*np.arctan2(y,x); v=v+(y*y*(1-x*x)+x*x*(1-y*y))/n/R**2
        t=np.degrees((ph+np.pi)%(2*np.pi)-np.pi)/8; out.append((t,np.degrees(np.sqrt(v))/8))
    T={q:(out[2][0][i],out[2][1][i],out[0][0][i],out[1][0][i]) for i,q in enumerate(S) if q not in HELD}
    return T,j['K1' if K==1 else 'K10' if K==10 else 'E'],plan(json.load(open(d+f'backend_properties_ibm_{chip}.json')))
def rank(v): return np.argsort(np.argsort(v)).astype(float)
def sp(a,b): return np.corrcoef(rank(a),rank(b))[0,1]
A={}
for day,f,c in JOBS:
    for arm,K in(('C',1),('C',10),('S',39)):
        T,lit,xy=turns(f,c,arm,K); D={q:min(math.dist(xy[q],xy[l]) for l in lit) for q in T}; A[day,c,K]=(T,D)
        t=np.array([T[q][0] for q in T]); z=np.array([T[q][0]/T[q][1] for q in T]); d=np.array([D[q] for q in T])
        print(f'\n{day} {c} {K} lit, {len(T)} qubits: turned past 1 deg minus {(t<=-1).sum()} plus {(t>=1).sum()} | past 3 errors minus {(z<=-3).sum()} plus {(z>=3).sum()} | past 2 errors minus {(z<=-2).sum()} plus {(z>=2).sum()} | all, minus {(t<0).sum()} plus {(t>0).sum()}, middle {np.median(t):+.2f}')
        for lo,hi in((0,1),(1,2),(2,3.7),(3.7,99)):
            k=(d>lo)&(d<=hi); print(f'   distance {lo}-{hi}: {k.sum()} qubits, 3 errors minus {(z[k]<=-3).sum()} plus {(z[k]>=3).sum()}, middle turn {np.median(t[k]) if k.any() else float("nan"):+.2f}')
        for s,nm in((-1,'minus'),(1,'plus')):
            L=sorted((q for q in T if s*T[q][0]/T[q][1]>=3),key=lambda q:-abs(T[q][0])); print('  ',nm,'3 errors:',' '.join(f'q{q} {T[q][0]:+.2f}({T[q][1]:.2f}) d{D[q]:.1f}' for q in L[:45]))
print('\nACROSS CHIPS')
keys=[('21 Oct','kingston'),('21 Oct','marrakesh'),('21 Oct','fez'),('22 Oct','fez')]
for K in(1,10,39):
    for a,b in itertools.combinations(keys,2):
        Ta,Da=A[(*a,K)]; Tb,Db=A[(*b,K)]; qs=sorted(set(Ta)&set(Tb)); x=np.array([Ta[q][0] for q in qs]); y=np.array([Tb[q][0] for q in qs]); zx=x/np.array([Ta[q][1] for q in qs]); zy=y/np.array([Tb[q][1] for q in qs]); d=np.array([Da[q] for q in qs]); same=max(abs(Da[q]-Db[q]) for q in qs)<1e-9
        line=f'{K} lit {a} ~ {b}: rank corr {sp(x,y):+.2f}'
        shell=np.digitize(d,[1.01,2.01,3.7]); obs=sp(x,y); nul=[]; nul2=[]
        for _ in range(4000):
            nul.append(sp(x,g.permutation(y))); p=np.arange(len(qs))
            for s in np.unique(shell): k=np.where(shell==s)[0]; p[k]=g.permutation(k)
            nul2.append(sp(x,y[p]))
        line+=f' (chance reaches it {np.mean(np.array(nul)>=obs):.4f}; dealt within the same distance, middle {np.median(nul2):+.2f}, reaches it {np.mean(np.array(nul2)>=obs):.4f}; same distances {same})'
        for nm,h in(('past 1 deg on both',(abs(x)>=1)&(abs(y)>=1)),('past 3 errors on both',(abs(zx)>=3)&(abs(zy)>=3))):
            ag=(x*y>0)&h; n=h.sum(); fa=(x[h]<0).mean() if n else 0
            base=[(x[abs(x)>=1]<0).mean(),(y[abs(y)>=1]<0).mean()] if nm[5]=='1' else [(x[abs(zx)>=3]<0).mean() if (abs(zx)>=3).any() else 0,(y[abs(zy)>=3]<0).mean() if (abs(zy)>=3).any() else 0]
            c=base[0]*base[1]+(1-base[0])*(1-base[1]); P=sum(math.comb(n,i)*c**i*(1-c)**(n-i) for i in range(ag.sum(),n+1))
            line+=f'\n     {nm}: {n}, same way {ag.sum()}, by chance from each chip\'s own share {c:.2f}, P {P:.3f}; disagree: '+' '.join(f'q{q} {x[i]:+.1f}/{y[i]:+.1f}' for i,q in enumerate(qs) if h[i] and not ag[i])
            if K<39: line+=' | agree: '+' '.join(f'q{q} {x[i]:+.1f}/{y[i]:+.1f}' for i,q in enumerate(qs) if ag[i])
        print(line)
