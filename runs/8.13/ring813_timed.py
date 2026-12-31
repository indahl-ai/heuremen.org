# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,io,contextlib,numpy as np
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'ring813.py')).read().replace("st=np.arange(150,300,.5)","st=np.arange(0,382,.5)")
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("A=F(X)")])
kk=ok&(kev>=25)&(kev<100); spike=(T>242.6)&(T<242.9); R=T[kk&~spike]; A=F(X); b=F(R); turn=mid.astype(int); off=np.arange(110,1000,3)
D=1/2048; t0,t1=40,340; e=np.arange(int((t1-t0)/D)+1)*D+t0; gx,gr=[np.histogram(q,e)[0].astype(float) for q in(X,R)]
def flat(g,lo,hi):
    k=int(2/D); w=np.hanning(k); w/=w.sum(); m=np.fft.irfft(np.fft.rfft(g,len(g)+k)*np.fft.rfft(w,len(g)+k),len(g)+k)[k//2:k//2+len(g)]; y=g/np.maximum(m,1e-9)-1; f=np.fft.rfftfreq(len(y),D); Y=np.fft.rfft(y); Y[(f<lo)|(f>hi)]=0; return np.fft.irfft(Y,len(y))
lag=np.arange(-.040,.0601,D); nl=np.round(lag/D).astype(int); U=np.arange(-100,101,2.)*1e-6; d0=np.arange(-.02,.0401,.0005)
def table(lo,hi,L=P/4):
    x,y=flat(gx,lo,hi),flat(gr,lo,hi); n=int(L/D); s=np.arange(int((8*P-t0)/D),int((40*P-t0)/D),n); C=np.array([[ (x[i:i+n]*y[i-j:i-j+n]).sum() for j in nl] for i in s]); return C,(s+n/2)*D+t0
def fit(C,t,m):
    best=(-1e9,)
    for u in U:
        c=np.array([np.interp(d0+u*(q-20*P),lag,r) for q,r in zip(t[m],C[m])]).sum(0); j=c.argmax()
        if c[j]>best[0]: best=(c[j],d0[j],u)
    return best[1:]
def arrow(m,d,u,roll=0,B=None):
    B=b if B is None else B; j=np.where(m)[0]; i=np.array([np.argmin(abs(st-(st[q]+roll*P))) for q in j]); a,bb=A[j],B[i]; c=(a*np.conj(bb)*np.exp(2j*np.pi*np.outer(d+u*(st[j]+.5-20*P),fr))).sum(0)/np.sqrt((abs(a)**2).mean(0)*(abs(bb)**2).mean(0)*len(j)*1.5); return np.convolve(c,np.ones(3)/3**.5,'same')
def say(n,m,d,u):
    z=arrow(m,d,u); k=88+int(z.real[88:99].argmax()); print(f'  {n:16s} at 92: {abs(z[92]):.1f}, arrow {np.degrees(np.angle(z[92])):+.0f} degrees, in step {z[92].real:+.1f}; {int((abs(z[off])>=abs(z[92])).sum())} of 297 other rates as big, {int((z.real[off]>=z[92].real).sum())} as much in step (their tallest {z.real[off].max():.1f}) | tallest in step 88 to 98: {z.real[k]:.1f} at {k}'); return z[92]
W=lambda lo,hi:(turn>=lo)&(turn<=hi)
print('TIMING FROM THE SLOWER LIGHT ALONE. Sign: RXTE late is plus'); rg=np.random.default_rng(8132); keep={}
for lo,hi in ((2,45),(2,25),(8,45)):
    C,t=table(lo,hi); m=(t>=9*P)&(t<32*P); d,u=fit(C,t,m); tn=(t/P).astype(int); q0=np.unique(tn[m]); o=[]
    for _ in range(200):
        q=rg.choice(q0,len(q0)); o.append(fit(C,t,np.concatenate([np.where(tn==v)[0] for v in q])))
    o=np.array(o); keep[lo,hi]=(d,u,C,t,tn,o); print(f'  {lo} to {hi} a second, turns 9 to 31: {d*1e3:+.1f} ms at turn 20 ({np.percentile(o[:,0],2.5)*1e3:+.1f} to {np.percentile(o[:,0],97.5)*1e3:+.1f}), slide {u*1e6:+.0f} millionths a second ({np.percentile(o[:,1],2.5)*1e6:+.0f} to {np.percentile(o[:,1],97.5)*1e6:+.0f}); 95 in 100, whole turns redrawn, 200 draws')
d,u,C,t,tn,o=keep[2,45]
print('  lag by four turns, 2 to 45 a second:',' '.join(f'{v}-{v+3}:{d0[np.array([np.interp(d0,lag,r) for r in C[(tn>=v)&(tn<v+4)]]).sum(0).argmax()]*1e3:+.1f}' for v in range(8,40,4)))
for key in keep:
    print(f'\n92 READ WITH THE TIMING FROM {key[0]} TO {key[1]} A SECOND')
    for lo,hi in ((9,31),(9,19),(12,19),(20,23),(24,31),(32,38)): say(f'turns {lo} to {hi}',W(lo,hi),*keep[key][:2])
print('\nTHE FAINTER BEAT NEAR 96, turns 32 to 38, with each timing')
for key in keep: z=arrow(W(32,38),*keep[key][:2]); print(f'  {key[0]} to {key[1]} a second: at 96 {abs(z[96]):.1f}, arrow {np.degrees(np.angle(z[96])):+.0f} degrees, in step {z[96].real:+.1f}; {int((z.real[off]>=z[96].real).sum())} of 297 other rates as much in step')
z=np.array([arrow(W(9,31),*q)[92] for q in o]); print(f'\nTHE TIMING\'S OWN ERROR CARRIED TO 92, turns 9 to 31, 200 redrawn timings: arrow {np.percentile(np.degrees(np.angle(z)),2.5):+.0f} to {np.percentile(np.degrees(np.angle(z)),97.5):+.0f} degrees, in step {np.percentile(z.real,2.5):.1f} to {np.percentile(z.real,97.5):.1f}')
print('\nONE HALF TIMES THE OTHER, 2 to 45 a second')
for n,mt,mr in (('odd turns time even',lambda q:q%2==1,lambda q:q%2==0),('even turns time odd',lambda q:q%2==0,lambda q:q%2==1)):
    dd,uu=fit(C,t,(tn>=9)&(tn<=31)&mt(tn)); print(f'  {n}: {dd*1e3:+.1f} ms, {uu*1e6:+.0f}'); say('turns 9 to 31',W(9,31)&mr(turn),dd,uu)
print('\nWRONG TURN OF THE OTHER CRAFT, turns 9 to 31, in step at 92:',' '.join(f'{r:+d}: {arrow(W(9,31),d,u,r)[92].real:+.1f}' for r in (-5,-4,-3,-2,-1,1,2,3,4,5)))
print('\nHOW OFTEN WOULD SOME OTHER TIMING DO AS WELL? every lag from -20 to +20 ms and every slide two low orbits allow, turns 9 to 31'); j=np.where(W(9,31))[0]; c=A[j]*np.conj(b[j]); nm=np.sqrt((abs(A[j])**2).mean(0)*(abs(b[j])**2).mean(0)*len(j)*1.5); tt=st[j]+.5-20*P; g=[]
for dd in np.arange(-.02,.0201,.00025):
    for uu in np.arange(-50,51,2)*1e-6: g.append(sum((c[:,k]*np.exp(2j*np.pi*k*(dd+uu*tt))).sum()/nm[k] for k in(91,92,93)).real/3**.5)
g=np.array(g); v=arrow(W(9,31),d,u)[92].real; print(f'  {int((g>=v).sum())} of {len(g)} timings, or {100*(g>=v).mean():.2f} in 100, bring 92 into step as well as {v:.1f}. The best any of them does is {g.max():.1f}')
b=F(T[kk]); print('\nWITH THE RHESSI SPIKE AT SECOND 242.7 LEFT IN'); say('turns 9 to 31',W(9,31),d,u); say('turns 32 to 38',W(32,38),d,u)
