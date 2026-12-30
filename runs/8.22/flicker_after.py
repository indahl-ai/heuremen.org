# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""DEFINED AFTER THE ANSWER, 30 Dec 2026. How much slow flicker each light had: 2010 against 2004, grid own, time-series clock.
Swing = root mean square inside the band as a share of the star's own light (sky off), counting noise taken off. Counting noise = same reader on Poisson copies of a flat star, 20 draws. X-rays the same way at twice the band, no sky taken off. (fill() already divides by the mean, so only the sky correction is applied here. The first copy divided twice and its numbers were wrong.)"""
import sys; sys.dont_write_bytecode=True
import numpy as np, tie as T; W=T.W; r=np.random.default_rng(1); print(__doc__)
def sw(y,m,lo,hi,sky):
    q=y[m].mean(); g=lambda v:(np.abs(W.band(W.fill(v,m),lo,hi)[m])**2).mean(); real=g(y.astype(float)); no=np.array([g(np.where(m,r.poisson(q,len(y)),0).astype(float)) for _ in range(20)]); k=(q-sky)/q; return (real-no.mean())/k**2/2,no.std()/k**2/2,m.sum()
n=8800; t=np.arange(n)/2; m=np.ones(n,bool); y=r.poisson(.4+2.1*(1+.071*np.sqrt(2)*np.sin(2*np.pi*.08*t)),(40,n)).astype(float); c=[sw(q,m,.04,.12,.4)[0] for q in y]; print('CHECK: a 7.1 in 100 swing laid on a 2004-like star, 40 tries, comes back as %.2f in 100'%(100*np.sqrt(np.mean(c))))
for f in('h2010_own_series','n1_own_series','n2_own_series'):
    S=T.runs(f+'.npz'); z=np.load(f+'.npz'); A=[];X=[]; print('\n'+f)
    for k,(L,x,a,b) in S.items():
        u=sw(L,a,.04,.12,float(z[k+'_sky'])); v=sw(x,b,.08,.24,0); A.append(u);X.append(v); s=lambda q:np.sign(q)*np.sqrt(abs(q))*100; print('  %-5s light %+5.1f in 100 (squared %.5f, noise error %.5f) | X-rays %+5.1f in 100'%(k,s(u[0]),u[0],u[1],s(v[0])))
    for nm,Q in(('light',A),('X-rays',X)): w=np.array([q[2] for q in Q],float); w/=w.sum(); m=sum(w*[q[0] for q in Q]); e=np.sqrt(sum(w**2*np.array([q[1] for q in Q])**2)); print('  JOINED %s: swing %+.2f in 100 | squared %.6f, noise error %.6f'%(nm,np.sign(m)*np.sqrt(abs(m))*100,m,e))
