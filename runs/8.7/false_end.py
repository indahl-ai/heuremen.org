# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,warnings; warnings.filterwarnings('ignore')
import numpy as np
H='~/repo/DISCO/holes/'; DR,SEED=int(sys.argv[1]),int(sys.argv[2])
sys.argv=['x']; P={'__file__':H+'grs1915_countdown.py','__name__':'page'}; exec(compile(open(H+'grs1915_countdown.py').read(),'grs1915_countdown.py','exec'),P)
part,own_step,low_at,mid,HALF,PIVOT=[P[k] for k in('part','own_step','low_at','mid','HALF','PIVOT')]
T,N=P['rows'](); D=T['day']; C=P['climbs'](T,N); m=(T['stand']==1)&(T['end']==1)&(T['R']<P['SLOW'])&(T['n']>=60); S=[(int(i),N[i],int(T['n'][i])) for i in np.flatnonzero(m)]
KEYS=('gain','gain 45 to 8 s left','gain 250 to 45 s left','miss','straight miss','share explained','readings')
def one(nu,n):
    o=np.full(7,np.nan)
    if n<20: return o
    nu=nu[:n]
    if len(nu)<20: return o
    a,e=part(nu,n); L=(n-np.arange(a,e)).astype(float); v=nu[a:e]; o[6]=((L>=8)&(L<=250)).sum()
    if len(L)<5: return o
    h,b,_=own_step(L,v); o[0]=b*HALF; o[1]=own_step(L,v,lo=8,hi=45,need=20,span=1.)[1]*HALF; o[2]=own_step(L,v,lo=45,hi=250,need=20,span=1.)[1]*HALF
    if np.isfinite(b):
        g=(L>=8)&(L<=250)&np.isfinite(v); w=1/L[g]; w/=w.sum(); y=v[g]; r=y-(h-b*np.log(L[g]/PIVOT)); o[3]=np.sqrt((w*r*r).sum()); X=L[g]-(w*L[g]).sum(); Y=y-(w*y).sum(); s=(w*X*Y).sum()/(w*X*X).sum(); o[4]=np.sqrt((w*(Y-s*X)**2).sum()); o[5]=1-o[3]**2/(w*Y*Y).sum()
    return o
def fakes(Q,rng):
    B=[low_at(nu) for _,nu,_ in Q]; up=np.array([n-b for b,(_,_,n) in zip(B,Q)]); ln=np.array([n for *_,n in Q]); dy=np.array([D[i] for i,_,_ in Q]); E=np.zeros((4,len(Q)),int)
    for j,(i,nu,n) in enumerate(Q):
        E[0,j]=rng.integers(B[j]+1,max(n,B[j]+2)); E[1,j]=rng.integers(1,n); k=rng.choice(np.flatnonzero(dy!=dy[j]),2); E[2,j]=ln[k[0]]; E[3,j]=B[j]+up[k[1]]
    return E
WAY=('A1 random second, bottom to jump','A2 random second, whole stretch','B1 another length, from the start','B2 another climb time, from the bottom')
def f(x): return ' '.join('%6.2f'%z for z in x)
def report(Q,nm):
    d=np.array([D[i] for i,_,_ in Q]); R=np.array([one(nu,n) for _,nu,n in Q]); ok=np.isfinite(R[:,0]); print('\n===== %s: %d stretches, %d with the page\'s fit, %d days'%(nm,len(Q),ok.sum(),len(set(d[ok]))))
    print('columns, middle day: '+' | '.join(KEYS)); print('REAL JUMP, every one that fits        ',f([mid(R[:,q],d) for q in range(7)]),'| closer than straight %d of %d'%((R[ok,3]<R[ok,4]).sum(),ok.sum()))
    rng=np.random.default_rng(SEED); M=np.array([fakes(Q,rng) for _ in range(DR)]); ln=np.array([n for *_,n in Q])
    for w in range(4):
        F=np.array([[one(nu,int(M[z,w,j])) for j,(_,nu,_) in enumerate(Q)] for z in range(DR)]); erl=M[:,w]<ln
        for side,sel in((('earlier than the jump',erl),) if w<2 else (('earlier than the jump',erl),('later than the jump',M[:,w]>ln))):
            A=F.copy(); A[~sel]=np.nan; g=np.isfinite(A[:,:,0])&ok; st=np.array([[mid(np.where(g[z],A[z,:,q],np.nan),d) for q in range(7)] for z in range(DR)]); rl=np.array([[mid(np.where(g[z],R[:,q],np.nan),d) for q in range(7)] for z in range(DR)])
            print('\n%s, %s'%(WAY[w],side)); print('   false ending, middle of %d draws     '%DR,f(np.nanmedian(st,0))); print('   draws, 2.5 and 97.5 in 100           ',f(np.nanquantile(st,.025,0)),'|',f(np.nanquantile(st,.975,0))); print('   real jump, the same stretches        ',f(np.nanmedian(rl,0)))
            print('   a draw: %.0f moved this way, %.0f still fit, %.0f can\'t; readings cut off, middle stretch %.0f, all %.0f of %d; false closer than straight %.0f in 100, real on the same %.0f'%(sel.sum(1).mean(),g.sum(1).mean(),(sel&ok).sum(1).mean()-g.sum(1).mean(),np.median(np.maximum(ln-M[:,w],0)[sel]),(np.maximum(ln-M[:,w],0)*sel).sum(1).mean(),ln.sum(),100*np.mean(A[:,:,3][g]<A[:,:,4][g]),100*np.mean(np.broadcast_to(R[:,3]<R[:,4],g.shape)[g])))
            for q in(0,1,3,5):
                h=np.isfinite(A[:,:,q])&g; c=h.sum(0)>=5; z=np.nanmedian(np.where(h,A[:,:,q],np.nan),0); c&=np.isfinite(R[:,q])
                if c.sum()<10: print('   %s: under 10 stretches'%KEYS[q]); continue
                x=(R[:,q]-z)[c]; dc=d[c]; lo,hi=P['redrawn'](lambda jj,e:mid(x[jj],e),dc,400,SEED); print('   %-22s real less the stretch\'s own middle false one %+.2f (%+.2f to %+.2f, whole moods redrawn, not proven); real is bigger in %d of %d'%(KEYS[q],mid(x,dc),lo,hi,(x>0).sum(),c.sum()))
print('8.7: does the countdown need the real jump? Same climbs, same readings, same fit, with the ending moved. Defined after the data.'); print('draws',DR,'seed',SEED)
report(C,'THE CLIMBS (sank 2 or more)'); report(S,'THE SLOW DAYS, no countdown')
