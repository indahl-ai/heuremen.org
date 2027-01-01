# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,numpy as np; sys.path.insert(0,'~/work/seat/crystal/work'); from decode import *
R='~/work/seat/crystal/raw/'; N=2048; NB=8
STAR={'a':('SGR 1900+14, 27 Aug 1998',R+'a/FS37_8c053e0-8c08630.gz',R+'a/FS3b_8c053f0-8c08630.gz',146830944,146831248,16,(5.0,5.35),[28,53.5,84,155],[7.7]),
      'b':('SGR 1806-20, 27 Dec 2004',R+'b/FS37_14abbea0-14abc9d2.gz',R+'b/FS3b_14abbea0-14abc9d4.gz',346800630,346801020,2,(7.3,7.8),[18,26,30,92,150,625,1840],[9.2])}
nm,f1,f2,a,b,step,Pr,PUB,NEW=STAR[sys.argv[1]]; rng=np.random.default_rng(int(sys.argv[2]))
rows=photons(f1,f2,a,b,step); X=np.concatenate([r['x'] for r in rows]); seg=[(r['t'],r['t']+min(step,r['cover']-1/128)) for r in rows]
J=[]
for s in seg:
    if J and abs(J[-1][1]-s[0])<.02: J[-1][1]=s[1]
    else: J.append(list(s))
cts=[np.histogram(X,np.arange(int((e-s)*N)+1)/N+s)[0].astype(float) for s,e in J]; on=[(s,c) for (s,e),c in zip(J,cts) if len(c)>=N]

s0,c0=max(on,key=lambda q:len(q[1])); lc=c0[:len(c0)//256*256].reshape(-1,256).sum(1); tt=np.arange(len(lc))*.125
lc=lc/np.convolve(lc,np.ones(121)/121,'same'); Ps=np.linspace(*Pr,400)
def spread(P):
    k=(tt/P%1*16).astype(int); m=np.bincount(k,lc,16)/np.maximum(np.bincount(k,minlength=16),1); return m.var()
P=Ps[np.argmax([spread(p) for p in Ps])]
W=[(i,j) for i,(s,c) in enumerate(on) for j in range(0,len(c)-N+1,N//4)]
ph=np.array([int(((on[i][0]+(j+N/2)/N-a)/P%1)*NB) for i,j in W]); turn=np.array([int((on[i][0]+(j+N/2)/N-a)//P) for i,j in W])
def specs(C):
    Y=np.fft.rfft(np.stack([C[i][j:j+N] for i,j in W]),axis=1); n=Y[:,0].real; p=2*np.abs(Y)**2/n[:,None]; return p/p[:,300:600].mean()*2
g=np.arange(-400,401)/N; g=np.exp(-g**2/2/.03**2); g/=g.sum()
slow=[np.convolve(np.pad(c,400,'reflect'),g,'valid') for s,c in on]
def score(S,w):
    A=np.stack([S[ph==k].mean(0) if (ph==k).any() else np.full(S.shape[1],2.) for k in range(NB)]); m=np.bincount(ph,minlength=NB)
    A=np.apply_along_axis(lambda v:np.convolve(v,np.ones(w)/w,'same'),1,A); return (A/2-1)*np.sqrt(m[:,None]*w/4)
LO,HI=12,200

fr=np.arange(N//2+1); u=np.log(np.maximum(fr,1)/50.)
def hiss(S,k):
    y=S[ph==k].mean(0); m=(fr>=8)&(fr<=400); c=np.zeros(3)
    from scipy.optimize import minimize
    B=np.stack([np.ones(m.sum()),u[m],u[m]**2]);
    def L(c): h=2+np.exp(np.clip(c@B,-12,8)); return (y[m]/h+np.log(h)).sum()
    r=min((minimize(L,x0,method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-3,fatol=1e-4)) for x0 in([-2,-1,0],[-4,-2,0],[0,-2,0])),key=lambda r:r.fun).x
    return 2+np.exp(np.clip(r[0]+r[1]*u+r[2]*u**2,-12,8))
S=specs([c for s,c in on]); H=[hiss(S,k) for k in range(NB)]
def score2(S,H,w):
    A=np.stack([np.convolve(S[ph==k].mean(0)/H[k]-1,np.ones(w)/w,'same') for k in range(NB)]); m=np.bincount(ph,minlength=NB); return A*np.sqrt(m[:,None]*w/4)

F,K,E={'a':(155,1,[(19,25),(26,29),(30,36)]),'b':(92.7,6,[(18,23),(24,27),(28,31),(32,38)])}[sys.argv[1]]; rng=np.random.default_rng(int(sys.argv[2]))
f=np.arange(int(F)-5,int(F)+7)
def pitch(T):
    o=[]
    for x,y in E:
        m=(ph==K)&(turn>=x)&(turn<=y); e=T[m].mean(0); fl=np.r_[e[f[0]-20:f[0]],e[f[-1]+1:f[-1]+21]].mean(); w=np.maximum(e[f]-fl*1.15,0); o.append((w*f).sum()/w.sum() if w.sum()>0 else np.nan)
    return np.array(o)
def made(sl,size):
    C=[]
    for (s,c),r in zip(on,slow):
        x=s+np.arange(len(r))/N; tt=(x-a)/P; g=np.clip((tt-E[0][0])/(E[-1][1]-E[0][0]),0,1); fr_=F+sl*(g-.5); pha=2*np.pi*np.cumsum(fr_)/N+np.cumsum(rng.normal(0,np.sqrt(2*np.pi*2.0/N*1.0),len(r)))
        C.append(rng.poisson(np.maximum(r*(1+np.sqrt(2)*size*np.sin(pha)*(((tt%1)*NB).astype(int)==K)),0)))
    return pitch(specs(C))
p=pitch(S); print(nm,'pitch by turns:',' '.join('%d-%d: %.1f'%(x,y,v) for (x,y),v in zip(E,p)),'| last minus first %+.1f'%(p[-1]-p[0]))
for sl in(0,3,-3): D=np.array([(lambda q:q[-1]-q[0])(made(sl,.17 if K==6 else .12)) for _ in range(60)]); D=D[np.isfinite(D)]; print('   made ring sliding %+d: reads %+.1f, 95 in 100 between %+.1f and %+.1f (%d)'%(sl,np.median(D),*np.percentile(D,[2.5,97.5]),len(D)))
