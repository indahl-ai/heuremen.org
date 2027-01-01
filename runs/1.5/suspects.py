# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""""""
import io,contextlib,sys
with contextlib.redirect_stdout(io.StringIO()): exec(open('~/work/seat/field/lineup.py').read().split("def deal(u,v,lab):")[0])
S0=list(Y['fez'][3]); E0=set(map(int,J1['info']['E'])); src=open('~/work/seat/field/dots.py').read().split("print('\\n%s: %d readings")[0]; OB={}; LIT={}; faint=0
for c in C:
    sys.argv=['x','ibm_'+c]; ns={}
    with contextlib.redirect_stdout(io.StringIO()): exec(src,ns)
    LIT[0]=E0
    for l in range(3): LIT[l+1]=set(map(int,ns['L'][l]['E']))
    for q,v,e in zip(S0,Y[c][0],Y[c][2]): OB[c,int(q),0]=(v,e)
    for v,q,o,l,e in zip(ns['y'],ns['nm'],ns['ok'],ns['lay'],ns['er']):
        if o: OB[c,int(q),l+1]=(v,e)
        else: faint+=1
D=np.linalg.norm(XY[:,None]-XY[None],axis=2); near=lambda q,p:{e for e in LIT[p] if e!=q and D[q,e]<=2.3}
print('readings %d, reach rows too faint to read %d'%(len(OB),faint))
def state(v,e): return 'L' if abs(v)>=3 and abs(v)>3*e else 'Q' if abs(v)<=1 else 'M'
print('LOUD %d QUIET %d between %d'%tuple(sum(state(*x)==k for x in OB.values()) for k in 'LQM'))
def susp(ob,c,q,hide=None):
    ps=[p for p in range(4) if p!=hide and (c,q,p) in ob]; lo=[p for p in ps if state(*ob[c,q,p])=='L' and near(q,p)]
    if not lo: return None,ps,lo
    s=set.intersection(*[near(q,p) for p in lo])
    for p in ps:
        if state(*ob[c,q,p])=='Q': s-=LIT[p]
    return s,ps,lo
def rows(ob):
    r=[]
    for (c,q,p),(v,e) in ob.items():
        n=near(q,p)
        if not n: continue
        s,ps,lo=susp(ob,c,q,p)
        if not s: continue
        r.append((c,q,p,abs(v),bool(s&n),round(min(D[q,x] for x in n),2),len(s)))
    return r
def gap(r):
    a=np.array([x[3] for x in r]); f=np.array([x[4] for x in r]); return (np.median(a[f])-np.median(a[~f]) if 0<f.sum()<len(f) else np.nan),a,f
g=np.random.default_rng(85)
def test(r,n=5000):
    o,a,f=gap(r); cl=np.array(['%s%.2f'%(x[0],x[5]) for x in r]); G=[np.where(cl==k)[0] for k in np.unique(cl)]; d=[]
    for _ in range(n):
        h=f.copy()
        for i in G: h[i]=f[g.permutation(i)]
        d.append(np.median(a[h])-np.median(a[~h]))
    return o,(np.sum(np.array(d)>=o)+1)/(n+1)
r=rows(OB); print('\nTEST 1, hidden pattern: %d rows, %d seats'%(len(r),len({x[1] for x in r})))
def show(r,t):
    o,p=test(r); _,a,f=gap(r); print('  %-22s a suspect lit: %d rows, middle %.1f, loud %d | every suspect dark: %d rows, middle %.1f, loud %d | gap %+.1f, dealt as big %.4f'%(t,f.sum(),np.median(a[f]),(a[f]>=3).sum(),(~f).sum(),np.median(a[~f]),(a[~f]>=3).sum(),o,p))
show(r,'all chips'); [show([x for x in r if x[0]==c],c) for c in C if 0<sum(x[4] for x in r if x[0]==c)<sum(x[0]==c for x in r)]; big=sorted(r,key=lambda x:-x[3])[5:]; show(big,'without 5 biggest')
show([x for x in r if x[2]!=0],'balls only'); show([x for x in r if x[1] not in (26,27,33,61,62,109,125,131)],'without seen names')
for nme in ('ONE CULPRIT','HABIT'):
    hit=0; gs=[]
    for t in range(200):
        ob={}; cu={}
        for (c,q,p),(v,e) in OB.items():
            if (c,q) not in cu: al=sorted(set().union(*[near(q,k) for k in range(4)])); vs=[abs(OB[c,q,k][0]) for k in range(4) if (c,q,k) in OB]; cu[c,q]=(al[g.integers(len(al))] if al else -1,max(vs))
            w0,sz=cu[c,q]; on=(w0 in LIT[p]) if nme=='ONE CULPRIT' else bool(near(q,p)); ob[c,q,p]=((-sz if on else 0)*(g.lognormal(0,.3))+g.normal(0,e),e)
        rr=rows(ob)
        if rr and 0<sum(x[4] for x in rr)<len(rr): o,p_=test(rr,200); gs.append(o); hit+=p_<.05
    print('  PLANT %-12s dealt under .05 in %d of %d worlds, middle gap %+.1f'%(nme,hit,len(gs),np.median(gs)))
print('\nNAMES: suspects from all four patterns, loud on two or more chips'); T2=[]; n0=0
for q in range(156):
    o=[]; lc=0
    for c in C:
        s,ps,lo=susp(OB,c,q)
        if not lo: continue
        lc+=1; o.append('%s: loud in %s, %s'%(c[0],lo,'NOBODY ALONE' if not s else ' '.join('q%d'%e for e in sorted(s)))); n0+=not s
        for p in lo:
            for e in near(q,p):
                mid=(nb[q]&nb[e])-LIT[p]; T2.append((c,q,e,p,bool(s) and len(s)<=3 and e in s,any((c,m,p) in OB and state(*OB[c,m,p])=='Q' for m in mid)))
    if lc>1: print('  q%-3d %s'%(q,' | '.join(o)))
sq={(c,q) for c,q,e,p,s,m in T2 if s}; a=[m for c,q,e,p,s,m in T2 if s]; b=[m for c,q,e,p,s,m in T2 if (c,q) in sq]; u=[m for c,q,e,p,s,m in T2 if (c,q) in sq and not s]
print('\nseat and chip cases with nobody alone to blame: %d'%n0); print('TEST 2, skipped seat: suspects %d of %d, cleared candidates of the same seats %d of %d'%(sum(a),len(a),sum(u),len(u)))
