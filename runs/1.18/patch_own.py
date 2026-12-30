# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,math,collections,itertools
import numpy as np
E=os.path.expanduser('~/work/seat/patch/exp/'); HELD=set()
def ev(a,n): return 1-2*np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:n].astype(float).mean(0),len(a)
def turns(z,meta,sel,nq):
    ph=0;v=0
    for mode,s in(('M',1),('D',-1)):
        r={}
        for st in('XX','YY'):
            ix=[i for i,m in enumerate(meta) if sel(m) and m['mode']==mode and m['setting']==st and m['N']==8]; assert len(ix)==2,(mode,st,ix)
            r[st]=ev(np.concatenate([z[f'fin_{i}'] for i in ix]),nq)
        (x,n),(y,_)=r['XX'],r['YY']; R=np.maximum(x*x+y*y,1e-9); ph=ph+s*np.arctan2(y,x); v=v+(y*y*(1-x*x)+x*x*(1-y*y))/n/R**2
    return np.degrees((ph+np.pi)%(2*np.pi)-np.pi)/8,np.degrees(np.sqrt(v))/8
def links(edges,lit):
    adj=collections.defaultdict(set)
    for a,b in edges: adj[a].add(b);adj[b].add(a)
    d={q:0 for q in lit};Q=collections.deque(lit)
    while Q:
        q=Q.popleft()
        for k in adj[q]:
            if k not in d:d[k]=d[q]+1;Q.append(k)
    return d,adj
edges=[tuple(e) for e in json.load(open(E+'2026-10-22-reach-run/job_reach_ibm_fez.json'))['info']['coupling_edges']]
_,ADJ=links(edges,[0])
def patch(q,dc=0,dr=0):
    if q%20<16: return ((q%20+dc)//4,(q//20+dr)//2)
    p={patch(k,dc,dr) for k in ADJ[q]}; return p.pop() if len(p)==1 and len(ADJ[q])==2 else None
runs=[]
for f,c in[('2026-10-21-control-run',c) for c in('fez','kingston','marrakesh')]+[('2026-10-22-dose-repeat','fez')]:
    j=json.load(open(E+f+f'/job_ibm_{c}.json'));z=np.load(E+f+f'/raw_ibm_{c}.npz')
    for arm,K,lit in(('C',1,j['K1']),('C',10,j['K10']),('S',39,j['E'])):
        t,e=turns(z,j['meta'],lambda m:m['arm']==arm and m['K']==K,len(j['S'])); runs.append((c,f[5:10]+f' {K} lit',lit,dict(zip(j['S'],zip(t,e)))))
for c in('fez','kingston','marrakesh'):
    j=json.load(open(E+f'2026-10-22-reach-run/job_reach_ibm_{c}.json'));z=np.load(E+f'2026-10-22-reach-run/raw_reach_ibm_{c}.npz')
    assert {frozenset(e) for e in j['info']['coupling_edges']}=={frozenset(e) for e in edges}
    for L,y in enumerate(j['info']['layouts']):
        t,e=turns(z,j['meta'],lambda m:m['layout']==L,len(y['S'])); runs.append((c,f'reach {L}',y['E'],dict(zip(y['S'],zip(t,e)))))
loud=lambda t,e:abs(t)>=3 and abs(t)>3*e
print('RUNS'); D=[]
for c,l,lit,T in runs:
    d,_=links(edges,lit);D.append(d); T={q:v for q,v in T.items() if q not in HELD}; print(f'{c:10} {l:14} {len(lit):2} pulsed {len(T):3} read, loud {sum(loud(*v) for v in T.values()):3}, can\'t be called loud (3 errors past 3 deg) {sum(3*e>3 for _,e in T.values())}')
def rows(dc=0,dr=0):
    out=[]
    for (c,l,lit,T),d in zip(runs,D):
        LP={patch(q,dc,dr) for q in lit}-{None}
        for q,(t,e) in T.items():
            p=patch(q,dc,dr)
            if q in HELD or p is None: continue
            out.append((c,q,d[q],p in LP,loud(t,e),t,e,l,sum(k in ADJ[q] for k in lit) if d[q]==1 else -1))
    return out
def matched(R,extra=False,lo=1):
    g=collections.defaultdict(lambda:{True:[],False:[]})
    for r in R:
        if r[2]>=lo: g[(r[0],r[1],r[2])+((r[8],) if extra else ())][r[3]].append(r)
    return {k:v for k,v in g.items() if v[True] and v[False]}
def score(M):
    lt=[r[4] for v in M.values() for r in v[True]];dk=[r[4] for v in M.values() for r in v[False]]
    a=[np.mean([r[4] for r in v[True]])-np.mean([r[4] for r in v[False]]) for v in M.values()]; return sum(lt),len(lt),sum(dk),len(dk),sum(x>0 for x in a),sum(x<0 for x in a)
def sign(a,b): n=a+b; return sum(math.comb(n,i) for i in range(a,n+1))/2**n if n else 1
R=rows()
for name,ex,lo in(('same chip, same qubit, same links',False,1),('  and same count of pulsed direct neighbors',True,1),('  two links or more only',False,2)):
    M=matched(R,ex,lo);s=score(M);print(f'\n{name}: {len(M)} sets, {len({k[1] for k in M})} qubits | lit loud {s[0]} of {s[1]} | dark loud {s[2]} of {s[3]} | louder lit {s[4]}, louder dark {s[5]}, sign test {sign(s[4],s[5]):.2g}')
    for c in('fez','kingston','marrakesh'): x=score({k:v for k,v in M.items() if k[0]==c}); print('   ',c,x)
    for dd in range(1,9):
        m={k:v for k,v in M.items() if k[2]==dd}
        if m: print('    links',dd,score(m))
M=matched(R);print('\nBY NAME, every matched set with a loud reading')
for k,v in sorted(M.items()):
    if any(r[4] for w in v.values() for r in w): print(f'  {k[0]} q{k[1]} links {k[2]}: LIT '+', '.join(f'{r[5]:+.1f}({r[6]:.1f}) {r[7]}' for r in v[True])+' | DARK '+', '.join(f'{r[5]:+.1f}({r[6]:.1f}) {r[7]}' for r in v[False]))
print('\nALL EIGHT GRID POSITIONS (columns slid, rows slid): sets, lit loud, lit n, dark loud, dark n, louder lit, louder dark')
for dr in(0,1):
    for dc in range(4): m=matched(rows(dc,dr)); s=score(m); print(f'  {dc},{dr}: {len(m)}',s,f'lit {s[0]/max(s[1],1):.2f} dark {s[2]/max(s[3],1):.2f}')
print('\nONLY q0 PULSED: patch of q0 =',sorted(q for q in range(156) if patch(q)==patch(0)))
for (c,l,lit,T),d in zip(runs,D):
    if len(lit)!=1: continue
    L=sorted((q for q,v in T.items() if q not in HELD and loud(*v)),key=lambda q:d[q]); inn=[q for q in T if patch(q)==patch(0) and q not in HELD]
    print(f'  {c} {l} pulsed {lit}: loud '+(', '.join(f'q{q} {T[q][0]:+.1f}({T[q][1]:.1f}) links {d[q]} '+('IN' if patch(q)==patch(0) else 'OUT' if patch(q) else 'NO PATCH') for q in L) or 'none'))
    print('     inside: '+', '.join(f'q{q} {T[q][0]:+.1f}({T[q][1]:.1f})' for q in inn)); o=[(abs(v[0]),v[1],q) for q,v in T.items() if q not in HELD and patch(q)!=patch(0)]; o.sort(reverse=True); print('     biggest outside: '+', '.join(f'q{q} {a:.1f}({e:.1f}) links {d[q]}' for a,e,q in o[:4]))
