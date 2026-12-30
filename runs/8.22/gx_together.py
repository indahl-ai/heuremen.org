# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""GX 339-4: THE SIX HELD STRETCHES TOGETHER, along the angle the infrared gave. Defined after gx_tie.py was read, so the angles had been seen.
A. ALONG THE INFRARED'S ANGLE: each stretch's tie is turned by the infrared's own angle, and its real part taken. Weighed by good seconds. Null: every stretch slid by its own random amount (100 s or more), 20,000 draws, two seeds.
B. ANY ONE ANGLE: length of the weighed complex sum, same draws.
C. LEAVE ONE OUT, by name.
D. PLANT: the infrared night itself, real light and real X-rays, cut to each stretch's length and dimmed to its shot noise. What would each stretch show if the visible carried the infrared's tie? Other X-ray pieces slid = the plant's own null.
E. LIFT BOTH WAYS, summed the same way: an upward bend lifts, a bend that levels off drops, a pure step tie does neither."""
import numpy as np; from gx_tie import *
def parts(L,X,a,b):
    L,X=fill(L,a),fill(X,b); return one(band(L,.04,.12))**2,one(band(X,.08,.24)),a,b
def table(p,x,a,b):
    n=len(p); s=np.arange(int(100/DT),n-int(100/DT),3); return tie(p,x,a&b),np.array([tie(p,np.roll(x,k),a&np.roll(b,k)) for k in s]),(a&b).sum()*DT
if __name__=='__main__':
    print(__doc__); S={}
    for nm,L,X,a,b in sets(): S[nm]=(np.where(a,np.nan_to_num(L),0),np.where(b,np.nan_to_num(X),0),a.copy(),b.copy())
    T={k:table(*parts(*v)) for k,v in S.items()}; ir=T['infrared'][0]; u=np.conj(ir)/abs(ir); K=['V1','V2','U1','U1b','U4','U5']; w=np.array([T[k][2] for k in K]); print(f'infrared tie {abs(ir):.3f} at {np.degrees(np.angle(ir)):+.0f} degrees; faint star in the same frames {abs(T["faint star (check)"][0]):.3f} at {np.degrees(np.angle(T["faint star (check)"][0])):+.0f}')
    def both(ks,seed,N=20000):
        r=np.random.default_rng(seed); W=np.array([T[k][2] for k in ks]); W=W/W.sum(); t=(W*np.array([T[k][0] for k in ks])).sum(); d=sum(W[i]*r.choice(T[k][1],N) for i,k in enumerate(ks)); A=(t*u).real; dA=(d*u).real; return A,(A-dA.mean())/dA.std(),(1+(dA>=A).sum())/(N+1),abs(t),np.degrees(np.angle(t)),(1+(abs(d)>=abs(t)).sum())/(N+1)
    print('\nBY NAME, along the infrared angle');
    for k in K: v=(T[k][0]*u).real; d=(T[k][1]*u).real; print(f'   {k:<4} {T[k][2]:.0f} s  {v:+.3f}  {(v-d.mean())/d.std():+.2f} errors')
    print('\nA and B, all six, two seeds'); [print('   along it %+.3f, %+.2f errors, chance %.5f | any angle %.3f at %+.0f, chance %.5f'%both(K,s)) for s in(1,2)]
    print('C, without each'); [print('   without %-4s'%k,'%+.3f, %+.2f errors, chance %.5f | any angle %.3f at %+.0f, chance %.5f'%both([q for q in K if q!=k],1)) for k in K]
    L,X,a,b=S['infrared']; g=np.random.default_rng(5); print('\nD, the infrared night dimmed to each stretch')
    G=np.load(D+'gx_half_seconds.npz'); tot=[];
    for k in K:
        c=S[k][0]; m=c[S[k][2]].mean(); star=m-float(G[k+'_sky']); n=min(len(c),len(L)); base=np.where(a,L/L[a].mean(),1.); V=[]
        for r in range(40):
            o=g.integers(0,len(L)-n+1); lam=np.clip(float(G[k+'_sky'])+star*base[o:o+n],0,None); y=g.poisson(lam).astype(float); aa,bb=a[o:o+n],b[o:o+n]
            if (aa&bb).sum()<200: continue
            V.append((tie(*parts(y,X[o:o+n],aa.copy(),bb.copy())[:2],aa&bb)*u).real)
        tot.append(np.mean(V)); print(f'   {k:<4} would show {np.mean(V):+.3f} (spread {np.std(V):.3f}); did show {(T[k][0]*u).real:+.3f}')
    print('   all six, by seconds: would show %+.3f, did show %+.3f'%((np.array(tot)*w).sum()/w.sum(),both(K,1)[0]))
    print('\nE, lift by name and together')
    J=[]
    for k in ['infrared']+K:
        L,X,a,b=S[k]; l,x=fill(L,a),fill(X,b); v=lift(l,x,a,b); d=np.array([lift(l,np.roll(x,q),a,np.roll(b,q)) for q in range(200,len(l)-200,25)]); J.append((v,d)); print(f'   {k:<9} {v:+.3f}  {(v-d.mean())/d.std():+.2f} errors')
    r=np.random.default_rng(3); W=w/w.sum(); t=sum(W[i]*J[i+1][0] for i in range(6)); d=sum(W[i]*r.choice(J[i+1][1],20000) for i in range(6)); print(f'   six together {t:+.3f}, slid middle {d.mean():+.3f}, 95 in 100 of slides {np.percentile(d,2.5):+.3f} to {np.percentile(d,97.5):+.3f}; as high {(d>=t).mean():.3f}, as low {(d<=t).mean():.3f}')
