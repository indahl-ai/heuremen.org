# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,numpy as np
R=os.path.expanduser('~/repo/DISCO/holes/raw/ah33_time/')
D=np.array([[float(v) for v in l.split()[:8]] for l in open(R+'bat/MAXIJ1820p070.lc.txt') if l.strip() and l[0]!='#']); D=D[(D[:,7]==0)&(D[:,0]<58540)]; T=D[:,0]+.5; X=D[:,1]
S=np.array([X[abs(T-a)<=1.5].mean() for a in T])
P=[l.split('\t') for l in open(R+'j1820_points.tsv').read().split('\n')[1:] if l]; A=np.array(sorted((float(b),float(c)) for a,b,c in P if a=='AMI')); EP=np.loadtxt(R+'ami_epochs.txt'); print(len(A),'AMI points,',len(EP),'printed epochs')
L=np.arange(-12,20.01,.5)
def scat(t,y,l,raw=False):
    x=np.interp(t-l,T,X if raw else S); k=(x>0)&(t-l>=T[0]);
    if k.sum()<max(6,.6*len(t)): return np.nan
    a=np.log10(x[k]); c=np.polyfit(a,y[k],1) if np.ptp(a)>0 else [0,y[k].mean()]; return np.sqrt(((y[k]-np.polyval(c,a))**2).sum()/(k.sum()-2))
def best(t,y,**w): v=np.array([scat(t,y,l,**w) for l in L]); return L[np.nanargmin(v)],v
def draw(n,b,r): i=np.concatenate([np.arange(s,s+b)%n for s in r.integers(0,n,int(np.ceil(n/b)))])[:n]; return np.sort(i)
def go(n,lo,hi):
    m=(A[:,0]>=lo)&(A[:,0]<hi); t,y=A[m].T; b,v=best(t,y); br,_=best(t,y,raw=True); print(f'{n}: {m.sum()} radio days, MJD {t[0]:.1f} to {t[-1]:.1f}; best lag {b:+.1f} d (X-ray not smoothed {br:+.1f}); scatter {np.nanmin(v):.3f}, at no lag {v[list(L).index(0)]:.3f}'); return t,y
OUT={}
for n,lo,hi in(('RISE',58189.2,58303.5),('RISE late',58204,58303.5),('RETURN',58380,58408.5),('RETURN late',58390.6,58408.5)):
    OUT[n]=go(n,lo,hi)
for sd in(1,2):
    r=np.random.default_rng(sd); B={}
    for n,(t,y) in OUT.items():
        q=[]
        for _ in range(400): i=draw(len(t),4 if len(t)<30 else 6,r); q.append(best(t[i],y[i])[0])
        B[n]=np.array(q); print(f'seed {sd} {n}: {np.percentile(q,2.5):+.1f} to {np.percentile(q,97.5):+.1f}')
    for a,b in(('RETURN','RISE'),('RETURN','RISE late'),('RETURN late','RISE late')): d=B[a]-B[b]; print(f'seed {sd} {a} minus {b}: middle {np.median(d):+.1f}, {np.percentile(d,2.5):+.1f} to {np.percentile(d,97.5):+.1f}, share at or under zero {(d<=0).mean():.3f}')
print('\nPLANTS: made-up radio on the real days, from the fitted line at a known lag, with the leftover scatter carried from day to day (memory of 2, 8 or 30 days). 400 each, seeds 3 and 4.')
def fitted(t,y,l): x=np.log10(np.interp(t-l,T,S).clip(1e-4)); k=np.interp(t-l,T,S)>0; c=np.polyfit(x[k],y[k],1); return np.polyval(c,x)
def plant(n,l,tau,sd,N=400):
    t,y=OUT[n]; r=np.random.default_rng(sd); b=fitted(t,y,l); s=np.nanmin(best(t,y)[1]); C=np.linalg.cholesky(s*s*np.exp(-abs(t[:,None]-t)/tau)+1e-9*np.eye(len(t))); return np.array([best(t,b+C@r.normal(size=len(t)))[0] for _ in range(N)])
pt={n:best(*OUT[n])[0] for n in OUT}
for tau in(2,8,30):
    for sd in(3,4):
        q={n:plant(n,pt[n],tau,sd) for n in('RISE','RETURN')}; z={n:plant(n,3.,tau,sd+10) for n in('RISE','RETURN')}
        f=lambda v:'%+.1f to %+.1f'%tuple(np.percentile(v,(2.5,97.5))); d=q['RETURN']-q['RISE']; e=z['RETURN']-z['RISE']
        print(f"memory {tau} d, seed {sd}: planted at the best lags, RISE reads {f(q['RISE'])}, RETURN {f(q['RETURN'])}, the gap {f(d)} | one shared lag of 3 days planted: a gap as big as {pt['RETURN']-pt['RISE']:.1f} in {(e>=pt['RETURN']-pt['RISE']).sum()} of 400")
