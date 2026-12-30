# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,json,os,numpy as np
sys.path.insert(0,os.path.expanduser('~/repo/experts/rigetti/PAIR_LOOK')); import p0_floor as F
raw=F.load('lookTri2'); K=np.array(F.KS,float); ln=F.links(); S=[i for i,q in enumerate(F.QS) if 1<=ln.get(q,9)<=3]; dist=np.array([ln[F.QS[i]] for i in S]); AA=(.03,.045,.06); n=1500
def ph(a): return np.array([F.hand(raw,'look',a,k)[S] for k in F.KS])
H={a:ph(a) for a in (0.0,)+AA}; amp=np.abs(H[0.0]); good=(amp.min(0)>.12); S=np.array(S)[good]; dist=dist[good]; H={a:h[:,good] for a,h in H.items()}
sd=lambda h:np.degrees(np.sqrt(((1-h.real**2)*h.imag**2+(1-h.imag**2)*h.real**2)/n)/np.abs(h)**2)
def slope(a):
    d=np.degrees(np.unwrap(np.angle(H[a]/H[0.0]),axis=0)); w=1/(sd(H[a])**2+sd(H[0.0])**2); xb=(w*K[:,None]).sum(0)/w.sum(0); x=K[:,None]-xb; d2=(w*x*d).sum(0)/(w*x*x).sum(0); return d2,(w*x*x).sum(0)
def halfvar(a): v=sd(H[a])**2; w=1/v; xb=(w*K[:,None]).sum(0)/w.sum(0); return 1/(w*(K[:,None]-xb)**2).sum(0)
D=np.array([slope(a)[0] for a in AA]); v0=halfvar(0.0); va=np.array([halfvar(a) for a in AA]); C=np.array([np.diag(va[:,s])+v0[s] for s in range(D.shape[1])]); I=np.linalg.inv(C); x=np.array(AA)/.06; P=np.arange(.2,6.01,.05)
def cost(D,I):
    out=[]
    for p in P: g=x**p; num=np.einsum('a,sab,bs->s',g,I,D); den=np.einsum('a,sab,b->s',g,I,g); out.append(np.einsum('as,sab,bs->s',D,I,D)-num**2/den)
    return np.array(out)
def ci(c): o=[]; m=c.shape[1]
def boot(c):
    r=[]
    for s in (1,2): g=np.random.default_rng(s); r.append(np.percentile([P[np.argmin(c[:,g.integers(0,c.shape[1],c.shape[1])].sum(1))] for _ in range(2000)],[2.5,97.5]).round(2).tolist())
    return r
c=cost(D,I); null=np.einsum('as,sab,bs->s',D,I,D); t=c.sum(1); at=lambda p:t[np.argmin(abs(P-p))]
print(f'spectators {D.shape[1]} (hand > 0.12 at every k, tone off); turn beyond tone-off, median deg/pulse',{a:round(float(np.median(D[i])),2) for i,a in enumerate(AA)}); print('  size that ignores sign, noise removed (rms)',{a:round(float(np.sqrt(max(np.mean(D[i]**2-va[i]-v0),0))),2) for i,a in enumerate(AA)})
print(f'best power {P[np.argmin(t)]:.2f} {boot(c)} | chi2: none {null.sum():.0f} (dof {3*D.shape[1]}), p=1 {at(1):.0f}, p=2 {at(2):.0f}, best {t.min():.0f} (dof {2*D.shape[1]-1})')
for l in (1,2,3):
    m=dist==l; print(f'   {l} link(s): n {m.sum()}, median',[round(float(v),2) for v in np.median(D[:,m],1)],f'best power {P[np.argmin(c[:,m].sum(1))]:.2f}')
g=np.random.default_rng(1); c1=np.einsum('a,sab,bs->s',x**2,I,D)/np.einsum('a,sab,b->s',x**2,I,x**2)
for p in (0,1,2):
    r=[]
    for _ in range(200):
        Y=(np.zeros_like(D) if p==0 else (x**p)[:,None]*c1)+np.array([g.multivariate_normal(np.zeros(3),C[s]) for s in range(D.shape[1])]).T; q=cost(Y,I).sum(1); r.append((P[np.argmin(q)],np.einsum('as,sab,bs->s',Y,I,Y).sum()))
    r=np.array(r); print(f'PLANTED {"no effect" if p==0 else "p="+str(p)}: read power median {np.median(r[:,0]):.2f} [{np.percentile(r[:,0],2.5):.2f}, {np.percentile(r[:,0],97.5):.2f}], chi2 none {np.median(r[:,1]):.0f}')
L=np.log(np.abs(np.array([H[a] for a in AA]))/np.abs(H[0.0])[None]); lo=np.array([np.median(-(K[:,None]*L[i]).sum(0)/(K**2).sum()) for i in range(3)]); print('coherence lost per pulse beyond tone off, median',{a:round(float(v),4) for a,v in zip(AA,lo)})
z=np.load(F.D4+'tune.npz'); ks=sorted(z.files,key=lambda k:json.loads(k)[1]); em=[F.IDX[q] for q in F.EM]; print('tune sweep, one axis: tone, pulsed qubits read 1, spectators read 1');
for k in ks: p=z[k].mean(0); print('  ',json.loads(k),p[em].round(2).tolist(),round(float(np.median(p[S])),3))
