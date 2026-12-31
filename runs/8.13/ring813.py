# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))+'/'; U=2**20
X=np.cumsum(np.load(HERE+'ring813_rxte.npz')['step'].astype(np.int64))/U
q=np.load(HERE+'ring813_rhessi.npz'); T=np.cumsum(q['step'].astype(np.int64))/U+q['start']/U-3.38; en=q['energy']; kev=en[q['det'],0]*q['ch']+en[q['det'],1]; ok=np.ones(len(T),bool); print('photons read: RXTE',len(X),'RHESSI front detectors',len(T))
P=7.563; N=2048; st=np.arange(150,300,.5); fr=np.arange(N//2+1); mid=(st+.5)/P
def F(x):
    x=np.sort(x); o=[]
    for s in st: c=np.histogram(x[np.searchsorted(x,s):np.searchsorted(x,s+1)],s+np.arange(N+1)/N)[0].astype(float); f=np.fft.rfft(c); o.append(f/np.sqrt(max(c.sum(),1)))
    return np.array(o)
def size(A,B,m,roll=0):
    a=A[m]; b=B[np.where(m)[0]+roll]; c=(a*np.conj(b)).sum(0)*np.exp(2j*np.pi*fr*.0055)/np.sqrt((abs(a)**2).mean(0)*(abs(b)**2).mean(0)*m.sum()*1.5); return abs(np.convolve(c,np.ones(3)/3**.5,'same'))
A=F(X); part=((mid%1)*8).astype(int); turn=mid.astype(int); off=np.arange(110,1000,3)
def say(n,z): k=88+int(z[88:99].argmax()); print(f'{n:52s} tallest {z[k]:.1f} at {k}; {int((z[off]>=z[k]).sum())} of {len(off)} other places as big')
B={'25 to 100 keV':F(T[ok&(kev>=25)&(kev<100)]),'all RHESSI light':F(T[ok]),'under 25 keV':F(T[ok&(kev<25)]),'over 100 keV':F(T[ok&(kev>=100)])}
t=(turn>=24)&(turn<=31)
for n,b in B.items(): say('turns 24-31, parts 3 to 6, '+n,size(A,b,t&(part>=3)&(part<=6)))
b=B['25 to 100 keV']; say('turns 24-31, whole turn',size(A,b,t)); say('turns 24-31, parts 0 1 2 7',size(A,b,t&~((part>=3)&(part<=6))))
for k in range(8): say(f'turns 24-31, part {k} alone',size(A,b,t&(part==k)))
for u,v in ((20,23),(32,38)): say(f'turns {u}-{v}, parts 3 to 6',size(A,b,(turn>=u)&(turn<=v)&(part>=3)&(part<=6)))
print()
rg=np.random.default_rng(813)
def null(m,b,n=2000):
    a=A[m][:,86:101]; c=a*np.conj(b[m][:,86:101])*np.exp(2j*np.pi*fr[86:101]*.0055)/np.sqrt((abs(A[m][:,86:101])**2).mean(0)*(abs(b[m][:,86:101])**2).mean(0)*m.sum()*1.5)
    g=(np.where(m)[0]//2); u,g=np.unique(g,return_inverse=True); o=[]
    for _ in range(n): z=(c*np.exp(2j*np.pi*rg.random((len(u),c.shape[1])))[g]).sum(0); z=abs(np.convolve(z,np.ones(3)/3**.5,'same'))[2:13]; o.append(z.max())
    return np.array(o)
whole=np.ones(len(turn),bool); p36=(part>=3)&(part<=6)
for w,pm in (('whole turn',whole),('parts 3 to 6',p36)):
    for u,v in ((20,23),(24,27),(28,31),(24,31),(32,35),(32,38)):
        m=(turn>=u)&(turn<=v)&pm; z=size(A,b,m); k=88+int(z[88:99].argmax()); s=null(m,b); print(f'{w}, turns {u}-{v}: at 92 {z[92]:.1f}, {int((z[off]>=z[92]).sum())} of 297 places as big | tallest {z[k]:.1f} at {k}, scrambled pairs as tall {int((s>=z[k]).sum())} of 2000')
print('wrong turn of the other craft, turns 24-31, whole turn, size at 92 and tallest 88 to 98:')
Pn=lambda r:np.argmin(abs(st[None]-(st[:,None]+r*P)),1)
for r in (-3,-2,-1,1,2,3): z=size(A,b[Pn(r)],t); print(f'  {r:+d}: {z[92]:.1f}, {z[88:99].max():.1f}')
print('energy steps, turns 24-31, whole turn: '+' | '.join(f'{lo} to {hi} keV {z[92]:.1f}, {int((z[off]>=z[92]).sum())} of 297' for lo,hi in ((10,25),(15,100),(20,100),(25,50),(50,100),(25,100),(30,100),(25,200),(100,200)) for z in [size(A,F(T[ok&(kev>=lo)&(kev<hi)]),t)]))
