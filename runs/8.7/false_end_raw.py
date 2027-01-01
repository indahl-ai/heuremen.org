# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,io,contextlib,warnings; warnings.filterwarnings('ignore')
import numpy as np
H='~/repo/DISCO/holes/'; DR,SEED=int(sys.argv[1]),int(sys.argv[2])
src=open(H+'grs1915_countdown_again.py').read(); src=src[:src.index('Q=np.array([x[1:] for x in res])')]
head,loop=src[:src.index('res=[]\n')],src[src.index('res=[]\n'):]
for a,b in(('L,F=run(x,a,e)','L,F=MOVE(x,a,e)'),('res.append((o,','res.append((J[-1],')): assert loop.count(a)==1; loop=loop.replace(a,b)
loop=compile(loop,'page loop','exec'); P={'__name__':'page'}; exec(head,P); R=P['R']; day=np.array([r['obs'][:11] for r in R]); J=[]; TR={}; P['J']=J
def go(move):
    J.clear(); TR.clear(); lost=[0]
    def MOVE(x,a,e):
        j=len(J); J.append(j); L,F=move(j,x,a,e); TR[j]=(L,F); return L,F
    P['MOVE']=MOVE
    with contextlib.redirect_stdout(io.StringIO()): exec(loop,P)
    o=np.full((len(R),8),np.nan)
    for q in P['res']:
        j=q[0]; L,F=TR[j]; lo=L[F.argmin()]; k=(L>=6)&(L<=max(min(lo,300),40))
        if k.sum()<12: continue
        near,far=k&(L<=45),k&(L>=45)
        o[j]=q[1],P['fit'](L[near],F[near],np.log2)[0]*-1 if near.sum()>=8 else np.nan,P['fit'](L[far],F[far],np.log2)[0]*-1 if far.sum()>=8 else np.nan,q[2],q[3],q[4],1-q[2]**2/max(np.var(F[k]),1e-12),k.sum()
    return o
E0={}; BT={}; ST={}
def real(j,x,a,e):
    L,F=P['run'](x,a,e); E0[j]=e; ST[j]=a; BT[j]=e-L[F.argmin()] if L is not None else np.nan; return L,F
X=go(real); ok=np.isfinite(X[:,0]); n=len(R); E=np.array([E0[j] for j in range(n)]); A=np.array([ST[j] for j in range(n)]); B=np.array([BT[j] for j in range(n)])
KEYS='gain | gain 45 to 6 s left | gain 250 to 45 s left | miss even steps | miss straight | miss 3/7 | share explained | readings'; f=lambda v:' '.join('%6.2f'%z for z in v); med=lambda Z:np.nanmedian(Z,0)
print('8.7, the 40 dips timed again from raw light: the same false endings. Defined after the data.'); print('draws',DR,'seed',SEED); print('columns, middle dip: '+KEYS); print('REAL JUMP, %d dips'%ok.sum(),f(med(X)),'| even steps closer than straight',(X[:,3]<X[:,4]).sum())
rng=np.random.default_rng(SEED); KEEP={}
def other(j): return rng.choice(np.flatnonzero((day!=day[j])&np.isfinite(B)))
ends={'A1 random second, bottom to jump':lambda j:rng.uniform(B[j],E[j]),'A2 random second, whole dip':lambda j:rng.uniform(A[j],E[j]),'B1 another dip\'s length, from the start':lambda j:A[j]+(lambda k:E[k]-A[k])(other(j)),'B2 another dip\'s climb time, from the bottom':lambda j:B[j]+(lambda k:E[k]-B[k])(other(j))}
for nm,end in ends.items():
    Z=np.full((DR,n,8),np.nan); S=np.zeros((DR,n))
    for z in range(DR):
        e2=np.array([end(j) for j in range(n)]); S[z]=e2-E
        def mv(j,x,a,e):
            if S[z,j]<0: return P['run'](x,a,e2[j])
            L,F=P['run'](x,a,e); return L+S[z,j],F
        Z[z]=go(mv)
    for side,s in(('earlier',S<0),('later',S>0)):
        g=s&np.isfinite(Z[:,:,0]);
        if g.sum()<10*DR/10: print('\n%s, %s: almost none fit'%(nm,side)); continue
        Y=np.where(g[:,:,None],Z,np.nan); W=np.where(g[:,:,None],X[None],np.nan); d=np.array([med(y) for y in Y]); w=np.array([med(y) for y in W])
        print('\n%s, %s than the jump\n   false ending, middle of %d draws  %s\n   draws, 2.5 and 97.5 in 100        %s | %s\n   real jump, the same dips          %s'%(nm,side,DR,f(med(d)),f(np.nanquantile(d,.025,0)),f(np.nanquantile(d,.975,0)),f(med(w))))
        print('   a draw: %.1f moved this way, %.1f fit, %.1f can\'t; seconds cut off or added, middle %.0f; even steps closer than straight: false %.0f in 100, real on the same %.0f'%(s.sum(1).mean(),g.sum(1).mean(),(s&~g).sum(1).mean(),np.median(abs(S[s])),100*np.mean(Z[:,:,3][g]<Z[:,:,4][g]),100*np.mean(np.broadcast_to(X[:,3]<X[:,4],g.shape)[g])))
        for q,k in((0,'gain'),(1,'gain 45 to 6 s left'),(3,'miss')):
            c=np.isfinite(Y[:,:,q]).sum(0)>=5; c&=np.isfinite(X[:,q]); x=(X[:,q]-np.nanmedian(Y[:,:,q],0))[c]
            if len(x)>=10: print('   %-20s real less the dip\'s own middle false one: middle %+.2f, half %+.2f to %+.2f; real is bigger in %d of %d'%(k,np.median(x),*np.percentile(x,[25,75]),(x>0).sum(),len(x)))
