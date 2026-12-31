# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,numpy as np
H=os.path.expanduser('~/work/'); sys.path.insert(0,H+'seat/crystal/work'); from decode import photons as ph2
RAW=H+'seat/crystal/raw/b/'; G=ph2(RAW+'FS37_14abbea0-14abc9d2.gz',RAW+'FS3b_14abbea0-14abc9d4.gz',346800630,346801020,2); print('RXTE row fields',G[0].dtype.names if hasattr(G[0],'dtype') else list(G[0])); X=np.concatenate([r['x'] for r in G])-346800630.
q=np.load(H+'check_l/light3/ring/flare.npz'); en=np.load(H+'check_l/light3/ring/energy.npy'); d=np.minimum(q['idx'],8); kev=en[d,0]*q['ch']+en[d,1]; ok=q['idx']<9; T=q['t']-3.38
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
