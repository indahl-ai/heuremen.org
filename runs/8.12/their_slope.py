# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Checking the authors' math for finding 8.12. arXiv 1211.1600 prints radio against X-ray for GX 339-4 as a power of 0.62 +- 0.01 (90%). Same 84 rows of their table, their printed errors. Defined after the data.
A straight line in the logs, distance to the line in both directions, extra scatter added until the misfit is 1 a degree. Then the range two ways: from rows alone, and with whole outbursts redrawn, because rows of one outburst sit on the same side of the line. Two seeds."""
import os,re,sys,numpy as np; from scipy.optimize import minimize_scalar,brentq
D=os.path.expanduser('~/repo/DISCO/holes/'); C={'__file__':D+'ah33.py','__name__':'x'}; s=open(D+'ah33.py').read(); keep=sys.argv; sys.argv=['x','none']
try: exec(compile(s,'ah33.py','exec'),C)
except SystemExit: pass
print(__doc__); R=[r for r in C['table']()[0] if r['hi'] and r['x']]; X=np.log10([r['x'][0] for r in R]); Y=np.log10([r['hi'][0] for r in R]); ex=np.array([r['x'][1]/r['x'][0]/np.log(10) for r in R]); ey=np.array([r['hi'][1]/r['hi'][0]/np.log(10) for r in R]); O=np.array([r['ob'] for r in R]); U=np.unique(O)
def chi(b,x,y,a,c,s): w=1/(c**2+b*b*a**2+s*s*(1+b*b)); m=(w*(y-b*x)).sum()/w.sum(); return (w*(y-b*x-m)**2).sum(),w
def nll(b,x,y,a,c,s): q,w=chi(b,x,y,a,c,s); return q-np.log(w).sum()-len(x)*np.log(1+b*b)
def one(x,y,a,c,s): return minimize_scalar(lambda b:chi(b,x,y,a,c,s)[0],bounds=(.2,1.5),method='bounded').x
def fit(x,y,a,c):
    f=lambda s:chi(one(x,y,a,c,s),x,y,a,c,s)[0]-(len(x)-2); s=brentq(f,1e-4,2) if f(1e-4)>0 else 0; return one(x,y,a,c,s),s
b,s=fit(X,Y,ex,ey); print(f'{len(R)} rows, {len(U)} outbursts: radio goes as X-ray to the {b:.3f}, extra scatter {s:.3f} in the log; printed errors alone, no extra scatter: {one(X,Y,ex,ey,0):.3f}')
q0=chi(b,X,Y,ex,ey,s)[0]; g=np.linspace(b-.1,b+.1,2001); v=[x for x in g if chi(x,X,Y,ex,ey,s)[0]-q0<2.706]; print(f'90% range counting every row by itself, scatter included: {v[0]:.3f} to {v[-1]:.3f}')
for sd in(1,2):
    r=np.random.default_rng(sd); w=[fit(*[z[r.integers(0,len(X),len(X))] for z in (X,)] ,*[None]*3)[0] for _ in ()]; A=[];B=[]
    for _ in range(1000):
        i=r.integers(0,len(X),len(X)); A.append(fit(X[i],Y[i],ex[i],ey[i])[0]); i=np.concatenate([np.where(O==u)[0] for u in r.choice(U,len(U))]); B.append(fit(X[i],Y[i],ex[i],ey[i])[0]) if len(np.unique(O[i]))>1 else None
    print(f'seed {sd}: 90% range, rows redrawn {np.percentile(A,5):.3f} to {np.percentile(A,95):.3f}; whole outbursts redrawn {np.percentile(B,5):.3f} to {np.percentile(B,95):.3f} (95%: {np.percentile(B,2.5):.3f} to {np.percentile(B,97.5):.3f})')
print('BY NAME, own slope where there are 5 rows and half a decade:',' | '.join(f'{u} {fit(X[O==u],Y[O==u],ex[O==u],ey[O==u])[0]:.2f} ({(O==u).sum()})' for u in U if (O==u).sum()>4 and np.ptp(X[O==u])>.5))
