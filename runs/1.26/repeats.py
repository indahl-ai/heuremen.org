# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys,os,json,numpy as np,multiprocessing as mp,collections
sys.path.insert(0,os.path.expanduser('~/work/seat/late_turn')); import split as S, worlds_noheld as Wn
L=S.L; CH=('fez','kingston','pittsburgh','boston','aachen','marrakesh','phoenix'); BD=((1.1,3),(3,20),(20,999),(3,999),(1.1,999))
def one(R,fill):
    out=[]
    for c,r,o,W,g in R:
        H=[{k:v[h] for k,v in o.items()} for h in(0,1)]; k,y=S.turns(H,L[c],fill)[0]; sg=abs(H[0][('K',9)]+H[1][('K',9)])/2/(o[('K',9)][2]/np.sqrt(2)); out.append((c,r,g,W,k,y,sg))
    return out
def rows(T,cut):
    by=collections.defaultdict(list); [by[t[2]].append(t) for t in T]; X=[]
    for g,ts in by.items():
        if len(ts)<2: continue
        for i,t in enumerate(ts):
            for j,w in enumerate(t[3]):
                p=[u[4][j] for n,u in enumerate(ts) if n!=i and u[6][j]>=cut]
                if p and t[6][j]>=cut: X.append((t[0],g,w,np.mean(p),t[4][j],t[5][j]))
    return X
def low(X,lo,hi,boot=0):
    X=[x for x in X if lo<=abs(x[3])<hi]
    if len(X)<5: return (np.nan,)*3+(len(X),0)
    s=np.sign([x[3] for x in X]); a=s*np.array([x[5] for x in X]); b=9*s*np.array([x[4] for x in X]); v=100*(1-a.sum()/b.sum()); ci=None
    for key in((lambda x:(x[0],x[2])),(lambda x:x[1])) if boot else ():
        u={}; ix=np.array([u.setdefault(key(x),len(u)) for x in X]); A=np.bincount(ix,a); B=np.bincount(ix,b); g=np.random.default_rng(1); i=g.integers(0,len(A),(boot,len(A))); q=np.percentile(100*(1-A[i].sum(1)/B[i].sum(1)),[2.5,97.5])
        if ci is None or q[1]-q[0]>ci[1]-ci[0]: ci=q
    return (v,)+tuple(ci if ci is not None else (0,0))+(len(X),len({(x[0],x[2]) for x in X}))
def fake(a):
    R,shape,fill,cut,sd=a; g=np.random.default_rng(sd); Q=[]
    for c,r,o,W,gr in R:
        H,sg=Wn.world(o,L[c],shape,cut,g); d={k:np.exp(1j*np.radians(5)*g.normal(size=len(W))) for k in o}; Q.append((c,r,{k:[H[0][k]*d[k],H[1][k]*d[k],sg[k]] for k in o},W,gr))
    X=rows(one(Q,fill),5); return (fill,shape,cut),[low([x for x in X if c is None or x[0]==c],3,999)[0] for c in CH+(None,)]+[low(X,3,20)[0]]
if __name__=='__main__':
    os.chdir(S.D); J=[r for r in json.load(open('turn_equation_rows.json')) if r['turn'] and '9' in r['turn']['seen'] and not(r['run'] in('901','902','903') and r['chip'] in('fez','pittsburgh'))]
    hd=lambda c,w:w in(84,86,144) or (c=='marrakesh' and w in(13,15,111,113,115,119)); todo=[(r['chip'],r['run'],[w for w in r['turn']['W'] if not hd(r['chip'],w)]) for r in J]
    with mp.Pool(8) as p:
        R0=p.map(S.load,todo,chunksize=2); R=[]; prev=None; gid=0
        for (c,r,W),x in sorted(zip(todo,R0),key=lambda t:(t[0][0],int(t[0][1]))):
            if ('K',9) not in x[2] or 9*L[c]>30.5: continue
            if prev is None or prev[0]!=c or prev[2]!=W or int(r)!=int(prev[1])+1: gid+=1
            R.append((c,r,x[2],W,gid)); prev=(c,r,W)
        n=collections.Counter(x[4] for x in R); print('runs',len(R),'layout groups',len(n),'alone',sum(v==1 for v in n.values()))
        f='%5.1f [%5.1f,%5.1f] n%4d q%3d'
        for fill in('line','curve'):
            T=one(R,fill)
            for cut in(5,0):
                X=rows(T,cut); print('\n## fill',fill,'| signal cut',cut,'| low at nine, by size of turn per pulse:',BD)
                for c in CH+(None,): print(' %-10s'%(c or 'ALL SEVEN'),' | '.join(f%low([x for x in X if c is None or x[0]==c],a,b,3000) for a,b in BD),flush=True)
        res=collections.defaultdict(list)
        for k,v in p.imap_unordered(fake,[(R,'line',fl,ct,s) for fl in('line',) for ct in(0.,.067) for s in range(12)]+[(R,'curve','line',0.,s) for s in range(8)]): res[k].append(v)
        print('\n## PLANTS with 5 degrees of drift per circuit, 3 degrees a pulse and up: mean (sd) per chip, all, then 3 to 20 all')
        for k,v in res.items(): v=np.array(v); print(k,' '.join('%s %.1f(%.1f)'%(c,m,s) for c,m,s in zip(CH+('ALL','ALL3-20'),v.mean(0),v.std(0))))
