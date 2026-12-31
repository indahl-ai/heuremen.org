# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,io,contextlib
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'ring813.py')).read()
src=src.replace("st=np.arange(150,300,.5)","st=np.arange(0,382,.5)")
exec(src[:src.index("A=F(X)")])
A=F(X); b=F(T[ok&(kev>=25)&(kev<100)]); part=((mid%1)*8).astype(int); turn=mid.astype(int); off=np.arange(110,1000,3)
na=np.array([((X>=s)&(X<s+1)).sum() for s in st]); nb=np.array([((T[ok&(kev>=25)&(kev<100)]>=s)&(T[ok&(kev>=25)&(kev<100)]<s+1)).sum() for s in st])
good=(na>20)&(nb>20); print('seconds with both craft: ',st[good].min(),'to',st[good].max()+1,'|',good.sum(),'half-stepped windows, turns',turn[good].min(),'to',turn[good].max())
def line(n,m):
    z=size(A,b,m); k=88+int(z[88:99].argmax()); print(f'{n:44s} {m.sum():4d} windows | at 92 {z[92]:.1f}, {int((z[off]>=z[92]).sum())} of 297 other rates as big | tallest 88 to 98: {z[k]:.1f} at {k}')
line('THE WHOLE FLARE, every second',good); line('whole flare, parts 3 to 6',good&(part>=3)&(part<=6)); line('first half, turns to 19',good&(turn<=19)); line('turns 20 on',good&(turn>=20)); line('turns 24 to 31, as on the page',(turn>=24)&(turn<=31)); line('whole flare without turns 24 to 31',good&~((turn>=24)&(turn<=31)))
print('\nEACH CRAFT ALONE, mean power at 92 with the two rates beside it (2 means nothing there), whole flare then turns 24 to 31')
for n,Q in (('RXTE',A),('RHESSI 25 to 100 keV',b)):
    for w,m in (('whole flare',good),('turns 24 to 31',(turn>=24)&(turn<=31))):
        p=2*(abs(Q[m])**2).mean(0); p=np.convolve(p,np.ones(3)/3,'same'); print(f'  {n:22s} {w:15s} {p[92]:.2f} | middle of 297 other rates {np.median(p[off]):.2f}, as big {int((p[off]>=p[92]).sum())} of 297')
print('\nTURN BY TURN, whole turn');
for u in range(turn[good].min(),turn[good].max()+1):
    m=good&(turn==u)
    if m.sum()<8: continue
    z=size(A,b,m); k=88+int(z[88:99].argmax()); print(f'  turn {u:2d}, from second {u*P-.0:.0f}: at 92 {z[92]:.1f}, {int((z[off]>=z[92]).sum()):3d} of 297 as big | tallest {z[k]:.1f} at {k}')
print('\nBLOCKS OF EIGHT TURNS')
for u in range(0,49):
    m=good&(turn>=u)&(turn<u+8)
    if m.sum()<90: continue
    z=size(A,b,m); print(f'  turns {u:2d} to {u+7:2d}: at 92 {z[92]:.1f}, {int((z[off]>=z[92]).sum()):3d} of 297 as big')

print("\nTHE ONE-SECOND PIECES OF arXiv:1808.09483 (page 13), starting 165.375 seconds after 21:30:51.378 UTC, which is second 22 on this clock, and one turn later. Mean of nothing is 2")
for s0 in (187.375,194.935):
    for n,q0 in (('RXTE',X),('RHESSI 25 to 100 keV',T[ok&(kev>=25)&(kev<100)])):
        c=np.histogram(q0[(q0>=s0)&(q0<s0+1)],s0+np.arange(N+1)/N)[0].astype(float); p=2*abs(np.fft.rfft(c))**2/c.sum(); k=88+int(p[88:99].argmax()); print(f'  second {s0:.3f}, turn {s0/P:.2f}, {n:22s} {int(c.sum()):5d} photons | tallest 88 to 98: {p[k]:.1f} at {k}, as big {int((p[off]>=p[k]).sum())} of 297')

print('\nTHE CRAFT MOVE. Both circle the Earth at about 7.5 km a second, so the light reaches one craft earlier or later than the other by an amount that can slide by up to .05 thousandths of a second each second. The same slide is offered to every rate, and each rate keeps its own best')
SL=np.arange(-.05,.0501,.0025)
def cross(m,roll=0): a=A[m]; bb=b[np.where(m)[0]+roll]; return a*np.conj(bb),np.sqrt((abs(a)**2).mean(0)*(abs(bb)**2).mean(0)*m.sum()*1.5)
def slid(m):
    c,n=cross(m); t0=st[m]+.5; t0=t0-t0.mean(); o=[]
    for d in SL: z=(c*np.exp(2j*np.pi*np.outer(t0*d*1e-3,fr))).sum(0)*np.exp(2j*np.pi*fr*.0055)/n; o.append(abs(np.convolve(z,np.ones(3)/3**.5,'same')))
    return np.array(o)
W={'the whole flare':good,'turns 9 to 21':good&(turn>=9)&(turn<=21),'turns 14 to 21':good&(turn>=14)&(turn<=21),'turns 24 to 31':good&(turn>=24)&(turn<=31),'turns 9 to 31':good&(turn>=9)&(turn<=31),'whole flare without 24 to 31':good&~((turn>=24)&(turn<=31))}
for n,m in W.items():
    O=slid(m); z=O.max(0); j=O[:,92].argmax(); k=88+int(z[88:99].argmax()); print(f'  {n:30s} no slide {O[len(SL)//2,92]:.1f} | best slide {SL[j]:+.4f} ms a second: {z[92]:.1f}, {int((z[off]>=z[92]).sum())} of 297 other rates as big at their own best | tallest 88 to 98: {z[k]:.1f} at {k}')
print('  all slides, turns 9 to 31 at 92:',' '.join(f'{d:+.3f}:{v:.1f}' for d,v in zip(SL,slid(W['turns 9 to 31'])[:,92])))
print('\nPHASE OF THE MATCH at 91 to 93, in parts of a beat, by stretch of four turns')
for u in range(8,40,4):
    m=good&(turn>=u)&(turn<u+4); c,n=cross(m); z=((c*np.exp(2j*np.pi*fr*.0055)).sum(0)/n)[91:94].sum()/3**.5; print(f'  turns {u:2d} to {u+3:2d}: size {abs(z):.1f}, phase {np.angle(z)/2/np.pi:+.2f}')
print('\nSCRAMBLED PAIRS for turns 14 to 21, ring813.py\'s own way, 88 to 98, and pairs taken from the wrong turn')
exec(src[src.index('def null('):src.index('whole=np.ones')])
m=W['turns 14 to 21']; z=size(A,b,m)
for seed in (813,814): rg=np.random.default_rng(seed); s=null(m,b,4000); print(f'  seed {seed}: tallest {z[88:99].max():.1f}, scrambled pairs as tall {int((s>=z[88:99].max()).sum())} of 4000')
for r in (-3,-2,-1,1,2,3): q0=size(A,b[np.argmin(abs(st[None]-(st[:,None]+r*P)),1)],m); print(f'  wrong turn {r:+d}: at 92 {q0[92]:.1f}, tallest {q0[88:99].max():.1f}')
print('  by RHESSI energy: '+' | '.join(f'{lo} to {hi} keV {z0[92]:.1f}, {int((z0[off]>=z0[92]).sum())} of 297' for lo,hi in ((10,25),(25,50),(50,100),(25,100),(100,200)) for z0 in [size(A,F(T[ok&(kev>=lo)&(kev<hi)]),m)]))
print('  by part of the turn: '+' | '.join(f'{k}: {size(A,b,m&(part==k))[92]:.1f}' for k in range(8)),'\n  turns 24 to 31 by part:  '+' | '.join(f'{k}: {size(A,b,W["turns 24 to 31"]&(part==k))[92]:.1f}' for k in range(8)))

print('\nTURNS 12 TO 19, a stretch that does not touch turns 20 to 23')
m=good&(turn>=12)&(turn<=19); z=size(A,b,m); print(f'  at 92 {z[92]:.1f}, {int((z[off]>=z[92]).sum())} of 297 other rates as big')
for seed in (813,814): rg=np.random.default_rng(seed); s=null(m,b,4000); print(f'  seed {seed}: tallest {z[88:99].max():.1f}, scrambled pairs as tall {int((s>=z[88:99].max()).sum())} of 4000')
print('  wrong turn of the other craft, at 92: '+', '.join(f'{r:+d}: {size(A,b[np.argmin(abs(st[None]-(st[:,None]+r*P)),1)],m)[92]:.1f}' for r in (-3,-2,-1,1,2,3)))
print('\nREAD THE WAY arXiv:1708.05702 DOES (page 12): one spectrum of the whole flare, smoothed with a bell .6 a second wide. They need a power of about 3 near 90 to see a beat. 2 means no beat')
print('Their .6 can be a sigma, a variance or a full width, so all three are printed. RHESSI has a spike at second 242.7, 1,586 photons in a hundredth of a second, so it is also read with .3 second there filled in evenly')
R=T[ok&(kev>=25)&(kev<100)]; sp=(R>242.6)&(R<242.9); side=((R>241.6)&(R<242.6)|(R>242.9)&(R<243.9)).sum()/2; rf=np.random.default_rng(817); R2=np.r_[R[~sp],242.6+.3*rf.random(int(side*.3))]
for n,q0 in (('RXTE',X),('RHESSI 25 to 100 keV',R),('RHESSI, spike filled in',R2)):
    for w,lo,hi in (('whole flare from second 22',22,370),('turns 24 to 31',24*P,32*P)):
        L=hi-lo; c=np.histogram(q0,np.arange(lo,hi,1/2048))[0].astype(float); p=2*abs(np.fft.rfft(c))**2/c.sum(); f0=np.arange(len(p))/(len(c)/2048)
        for lab,sg in (('sigma .6',.6),('variance .6',.6**.5),('full width .6',.6/2.3548)):
            g=np.array([np.average(p[abs(f0-v)<4],weights=np.exp(-.5*((f0[abs(f0-v)<4]-v)/sg)**2)) for v in np.r_[np.arange(88,98.1,.125),off]]); k=g[:81].argmax(); print(f'  {n:24s} {w:27s} {lab:14s} tallest 88 to 98: {g[k]:.2f} at {88+k*.125:.2f} | as big {int((g[81:]>=g[k]).sum())} of 297 other rates, their tallest {g[81:].max():.2f}')
