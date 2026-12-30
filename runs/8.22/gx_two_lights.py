# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""GX 339-4: IS THE HALF-LAP TURN BETWEEN INFRARED AND VISIBLE/UV REAL, OR MADE BY A CHOICE OR BY THE HOUR? Defined after gx_together.py.
1. CHOICES (band edges, step only or loud beats counting more, X-ray without its echo): angle and chance for the six together, and for the infrared.
2. SAME HOUR: the infrared's tie in the very seconds each overlapping stretch covers.
3. LIGHT AGAINST LIGHT in shared seconds: infrared slow step against UV slow step, one for one, and both squared.
4. READER CHECK: made-up nights, real X-rays and real gaps, light laid tied at angle 0 and at 180 with the visible's shot noise, and nights with no tie: what angle and chance come back."""
import numpy as np,sys; from multiprocessing import Pool; from gx_tie import *
K=['V1','V2','U1','U1b','U4','U5']; G=np.load(D+'gx_half_seconds.npz'); I=np.load(D+'ir_half_seconds.npz')
S={nm:(np.where(a,np.nan_to_num(L),0),np.where(b,np.nan_to_num(X),0),a.copy(),b.copy()) for nm,L,X,a,b in sets()}
def steps(L,X,a,b,lo=.04,hi=.12,loud=False,echo=False):
    l=band(fill(L,a),lo,hi); fx=fill(X,b); x2=band(fx,2*lo,2*hi)
    if echo: x=band(fx,lo,hi); k=(x[b]**2*np.conj(x2[b])).mean().conj()/(np.abs(x[b])**4).mean(); x2=x2-k*x**2
    if loud: p,q=l**2,x2; return p/np.sqrt((np.abs(p[a])**2).mean()),q/np.sqrt((np.abs(q[b])**2).mean())
    return one(l)**2,one(x2)
def tab(p,x,a,b): n=len(p); return tie(p,x,a&b),np.array([tie(p,np.roll(x,k),a&np.roll(b,k)) for k in range(200,n-200,7)]),(a&b).sum()*DT
def join(T,N=20000,seed=1):
    w=np.array([t[2] for t in T]); w=w/w.sum(); r=np.random.default_rng(seed); t=sum(w[i]*T[i][0] for i in range(len(T))); d=sum(w[i]*r.choice(T[i][1],N) for i in range(len(T))); return abs(t),np.degrees(np.angle(t)),(1+(abs(d)>=abs(t)).sum())/(N+1)
def choice(c):
    nm,kw=c; T=[tab(*steps(*S[k],**kw),S[k][2],S[k][3]) for k in K]; i=tab(*steps(*S['infrared'],**kw),*S['infrared'][2:]); f=tab(*steps(*S['faint star (check)'],**kw),*S['infrared'][2:]); return nm,join(T),join(T[1:]),join([i]),join([f]),[round(float(np.degrees(np.angle(t[0])))) for t in T]
def made(a):
    kind,s=a; r=np.random.default_rng([kind,s]); T=[]
    for k in K:
        L,X,m,b=S[k]; x2=band(fill(X,b),.08,.24); n=len(X); sky=float(G[k+'_sky']); star=L[m].mean()-sky; u=band(r.normal(size=n),.04,.12); u/=np.abs(u).std()+np.abs(u).mean()
        if kind: h=np.sqrt(one(x2)*(1 if kind==1 else -1)); h=np.where(np.r_[True,np.cumprod(np.where((h[1:]*np.conj(h[:-1])).real<0,-1,1))>0],h,-h); u=.5*np.abs(u).mean()*h+.5*u
        l=.10*np.sqrt(2)*u.real/u.real.std()/np.sqrt(2); y=r.poisson(np.clip(sky+star*(1+l),0,None)).astype(float); T.append(tab(*steps(y,X,m,b),m,b))
    return (kind,)+join(T,4000,s)
if __name__=='__main__':
    print(__doc__); C=[('as first read',{}),('band .05 to .11',dict(lo=.05,hi=.11)),('band .03 to .13',dict(lo=.03,hi=.13)),('band .06 to .10',dict(lo=.06,hi=.10)),('loud beats count more',dict(loud=True)),('X-ray echo taken off',dict(echo=True)),('loud, echo off',dict(loud=True,echo=True))]
    with Pool(7) as P: R=P.map(choice,C); M=P.map(made,[(k,s) for k in(0,1,2) for s in range(60)],chunksize=4)
    print('1. size, angle, chance'); f=lambda v:'%.3f %+4.0f %.4f'%v
    for nm,a,b,i,s,an in R: print(f'  {nm:<22} six {f(a)} | without V1 {f(b)} | infrared {f(i)} | faint star {f(s)} | by name {an}')
    ti=I['t']; print('\n2 and 3. SAME SECONDS'); pi,xi=steps(*S['infrared']); li=band(fill(S['infrared'][0],S['infrared'][2]),.04,.12); al=[]
    for k in K:
        t=G[k+'_t']; j=np.searchsorted(ti,t+1e-6)-1; ok=(j>=0)&(j<len(ti)); ok&=np.abs(t-ti[np.clip(j,0,len(ti)-1)])<DT;
        if ok.sum()<400: print('  ',k,'no shared seconds with the infrared'); continue
        L,X,a,b=S[k]; q=np.where(ok)[0]; jj=j[q]; m=a[q]&S['infrared'][2][jj]; lu=band(fill(L,a),.04,.12)[q]; irr=li[jj]; mm=S['infrared'][2]&S['infrared'][3]; w=mm.copy(); w[:jj[0]]=False; w[jj[-1]+1:]=False; t0=tie(pi,xi,w)
        z=tab(one(irr),one(lu),m,np.ones(len(m),bool)); z2=tab(one(irr)**2,one(lu)**2,m,np.ones(len(m),bool)); al.append((z,z2)); print(f'   {k}: clocks {np.median(t[q]-ti[jj]):+.2f} s apart, {m.sum()*DT:.0f} s with both lights | infrared tie here {abs(t0):.3f} at {np.degrees(np.angle(t0)):+.0f} | infrared against UV, one for one {f(join([z]))} | squared {f(join([z2]))}')
    if al: print('   together: one for one',f(join([x[0] for x in al])),'| squared',f(join([x[1] for x in al])))
    print('\n4. MADE-UP NIGHTS, 60 each'); M=np.array(M)
    for k,n in((0,'no tie'),(1,'tied at 0'),(2,'tied at 180')): v=M[M[:,0]==k]; e=(v[:,2]-(180 if k==2 else 0)+180)%360-180; print(f'   {n:<12} size {v[:,1].mean():.3f}; chance under .01 in {(v[:,3]<.01).mean():.2f}, under .05 in {(v[:,3]<.05).mean():.2f}; within 45 degrees of what was laid {(abs(e)<45).mean():.2f}')
    print('LOOKS here: 7 choices x 4 rows + 3 overlaps x 3')
