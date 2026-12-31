# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import csv, hashlib, time, numpy as np
import sys; D0=sys.argv[1].rstrip('/')+'/'; f=D0+'grs1915_hump.py'; src=open(f).read(); print('reader sha256',hashlib.sha256(src.encode()).hexdigest()[:16]); t9=time.time()
H={'__file__':f,'__name__':'x'}; a_=sys.argv; sys.argv=['x']; exec(compile(src,f,'exec'),H); sys.argv=a_
load,lined,same,dealt,again,moods,W6,P0,EDGE=[H[k] for k in ('load','lined','same','dealt','again','moods','W6','P0','EDGE16')]
B,a,e,G,L,M,led=load(('silent',)); B2,a2,e2,G2,L2,M2,_=load(('deep','quiet'),('soft','hard','slow','unread')); d,d2=L['day'],L2['day']
near=np.exp(L2['soft'])>=6; U2,T2=lined(G2[near][:,W6],L2['soft'][near],P0,d2[near]); hd=np.array([b['hard'] for b in B]); af=np.array([b['after'] for b in B]); looked=0
print('loaded in %.0f s'%(time.time()-t9),flush=True)
for nm,k in (('HARD',hd>=EDGE),('SOFT',hd<EDGE),('SOFT, right after a tick',(hd<EDGE)&(af=='tick')),('SOFT, no tick before',(hd<EDGE)&(af!='tick'))):
    U1,T1=lined(G[k][:,W6],L['soft'][k],P0,d[k]); K,O,D=same(T1,U1,T2,U2); t=O.sum(1); i=t.argmax(); w=K[(again(D,np.random.default_rng(1))@O.T).argmax(1)]
    print('\n%s: %d blocks, %d days with both; best factor x%.2f [%.2f, %.2f] (moods redrawn, 1000), gain %.0f there, %.0f at x1.00'%(nm,k.sum(),len(D),K[i],*np.quantile(w,[.025,.975]),t[i],t[np.argmin(abs(K-1))]))
    for seed in (1,2):
        t0,ta,tb,m=dealt(T1,U1,T2,U2,np.random.default_rng(seed)); looked+=1
        print('  seed %d, another day\'s beat, best factor found again, 2000 deals: middle %.0f, most %.0f, as much as its own (%.0f) in %.4f | whole moods (%d): middle %.0f, most %.0f, as much in %.4f'%(seed,np.median(ta),ta.max(),t0,np.mean(ta>=t0),m,np.median(tb),tb.max(),np.mean(tb>=t0)),flush=True)

    STEP=H['STEP']; s=int(round(np.log(K[i])/STEP)); R=np.array([T1[list(U1).index(x)] for x in D]); c=np.array([int(T2[list(U2).index(x)].argmax()) for x in D]); n=R.shape[1]
    X=R[:,np.clip(c+s,0,n-1)]; own=np.diag(X).copy(); oth=np.array([np.median(np.delete(X[j],j)) for j in range(len(D))]); q=own-oth; o=np.argsort(-q)
    print('  day by day at that factor: own beat better than the middle other day on %d, worse on %d, even on %d. Total lead %.0f; ten biggest leads %s; ten biggest losses %s'%((q>0).sum(),(q<0).sum(),(q==0).sum(),q.sum(),' '.join('%d:%+.0f'%(D[j],q[j]) for j in o[:10]),' '.join('%d:%+.0f'%(D[j],q[j]) for j in o[::-1][:10])))

rd=lambda f:list(csv.DictReader([l for l in open(D0+f) if l[0]!='#'],delimiter='\t')); fl=lambda r,c:float(r[c]) if r.get(c) not in(None,'','nan') else np.nan
R=rd('grs1915_hump.tsv'); S={int(float(r['day'])) for r in rd('grs1915_every.tsv') if fl(r,'beat_share')>=.6}
print('\nTHE COUNTS WITHIN 15 IN 100, days with a standing beat first; whole moods of days dealt, 2000 deals')
for kd in ('hard','soft'):
  for ow in (True,False):
    A=np.array([[int(float(r['day'])),fl(r,'hump_pitch'),fl(r,'pitch_its_soft_light_calls_for'),fl(r,'gain')] for r in R if r['kind']==kd and (int(float(r['day'])) in S)==ow]); A=A[np.isfinite(A).all(1)]
    U=np.unique(A[:,0]); I=[np.flatnonzero(A[:,0]==u) for u in U]; w=np.maximum(A[:,3],.1); LH=np.log(A[:,1]); C=np.log(A[:,2]); hit=lambda c:int(sum(abs(np.average(LH[i]-c[i],weights=w[i]))<np.log(1.15) for i in I)); h=hit(C); se=moods(U); Mo=[np.flatnonzero(se==z) for z in range(se.max()+1)]; out=[]
    for seed in (1,2):
        g=np.random.default_rng(seed); n=[]
        for _ in range(2000):
            p=np.roll(np.concatenate([Mo[z] for z in g.permutation(len(Mo))]),g.integers(len(U))); c=C.copy()
            for i,j in zip(I,p): c[i]=g.choice(C[I[j]],len(i))
            n.append(hit(c))
        n=np.array(n); looked+=1; out.append('middle %.0f (95 of 100: %d to %d), as many in %.4f'%(np.median(n),*np.percentile(n,[2.5,97.5]),(n>=h).mean()))
    print('  %s, %s: %d of %d days, %d moods | %s'%(kd,'standing beat' if ow else 'no standing beat',h,len(U),len(Mo),' || '.join(out)),flush=True)
print('\nthings looked at: %d deals; %.0f s'%(looked,time.time()-t9))
