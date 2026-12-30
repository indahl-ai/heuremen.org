# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import numpy as np,dose as X
from contextlib import redirect_stdout
K=X.K; AA=X.AA; x=np.array(AA)/.06; P=np.arange(.2,8.01,.05); H=X.H; dist=X.dist
def read(H):
    d=np.array([np.degrees(np.angle(H[a]/H[0.0])) for a in AA]); st=np.abs((np.diff(d,axis=1)+180)%360-180); ok=(np.min([np.abs(H[a]).min(0) for a in H],0)>.12)&(st.max((0,1))<90)
    d=np.degrees(np.unwrap(np.radians(d),axis=1)); xb=K-K.mean(); T=(xb[None,:,None]*d).sum(1)/(xb**2).sum(); Lc=-np.array([(xb[:,None]*np.log(np.abs(H[a])/np.abs(H[0.0]))).sum(0)/(xb**2).sum() for a in AA]); return T[:,ok],Lc[:,ok],ok
def fit(Y,s,B=1000):
    g=np.random.default_rng(s); m=np.median(Y,1); b=np.array([np.median(Y[:,g.integers(0,Y.shape[1],Y.shape[1])],1) for _ in range(B)]); I=np.linalg.pinv(np.cov(b.T)+1e-12*np.eye(3))
    def one(y):
        G=x[None,:]**P[:,None]; A=np.einsum('pa,ab,b->p',G,I,y)/np.einsum('pa,ab,pb->p',G,I,G); r=y[None]-A[:,None]*G; c=np.einsum('pa,ab,pb->p',r,I,r); i=np.argmin(c); return P[i],c
    p,c=one(m); q=[one(v)[0] for v in b]; return m,np.percentile(b,[2.5,97.5],0),p,np.percentile(q,[2.5,97.5]),c
T,Lc,ok=read(H); print('spectators kept',ok.sum(),'of',len(ok),{int(l):int((dist[ok]==l).sum()) for l in (1,2,3)})
at=lambda c,p:c[np.argmin(abs(P-p))]
for nm,Y in (('TURN deg/pulse',T),('COHERENCE LOST ln/pulse',Lc)):
    for s in (1,2): m,b,p,ci,c=fit(Y,s); print(nm,'seed',s,'|',{a:f'{m[i]:+.4f} [{b[0][i]:+.4f}, {b[1][i]:+.4f}]' for i,a in enumerate(AA)},f'| power {p:.2f} [{ci[0]:.2f}, {ci[1]:.2f}] | chi2 p=1 {at(c,1):.1f}, p=2 {at(c,2):.1f}, p=3 {at(c,3):.1f}, p=4 {at(c,4):.1f} (2 dof)')
print('within-spectator link, turn vs coherence lost at 0.06, rank corr',round(float(np.corrcoef(np.argsort(np.argsort(np.abs(T[2]))),np.argsort(np.argsort(Lc[2])))[0,1]),2))
g=np.random.default_rng(3); n=1500
for pw in (0,1,2,3):
    r=[]
    for _ in range(60):
        S={}
        for a in (0.0,)+AA:
            f=0 if (a==0 or pw==0) else (a/.06)**pw; h=H[0.0]*np.exp(1j*np.radians(np.median(T[2])*f*K)[:,None]-np.median(Lc[2])*f*K[:,None]); q=lambda v:2*g.binomial(n,np.clip((1+v)/2,0,1))/n-1; S[a]=q(h.real)+1j*q(h.imag)
        t,l,_=read(S); r.append((fit(t,1,150)[2],fit(l,1,150)[2]))
    r=np.array(r); print(f'PLANTED p={pw}: turn reads {np.median(r[:,0]):.2f} [{np.percentile(r[:,0],2.5):.2f}, {np.percentile(r[:,0],97.5):.2f}] | coherence reads {np.median(r[:,1]):.2f} [{np.percentile(r[:,1],2.5):.2f}, {np.percentile(r[:,1],97.5):.2f}]')
