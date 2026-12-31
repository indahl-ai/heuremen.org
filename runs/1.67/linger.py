# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,sys,numpy as np
H=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/'); R=os.path.expanduser('~/repo/arxiv_one_readout/control_run/')
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 7); W=lambda x:(x+180)%360-180; f=lambda d:', '.join('%g us %.2f'%(k,v) for k,v in d.items())
def mean(a,n): return np.array([(1-2.*((a[:,a.shape[1]-1-k//8]>>(k%8))&1)).mean() for k in range(n)])
def total(tau,T,on=1.,N=8,m=1000):
    x=a=0.; s=[]; dt=T/m
    for i in range(N*m): x+=dt*((i%m<on*m)-x/tau); a+=x*dt; s.append(a)
    return np.array(s)[m-1::m]
def grow(tau,T,lo,hi,on=1.): s=total(tau,T,on); return (s[hi-1]/hi)/(s[lo-1]/lo)
def med(r): x=np.median(rng.choice(r,(4000,len(r))),1); return '%.3f (%.3f to %.3f), %d neighbors'%(np.median(r),*np.percentile(x,(2.5,97.5)),len(r))
deg=lambda z:np.degrees(np.angle(z)); big=lambda a:(abs(a)>=2)&(abs(a)<=14)
def turns(z): a=deg(z[0,1]*np.conj(z[0,0])); b=deg(z[1,1]*np.conj(z[1,0])); return a/4,(2*a+W(b-2*a))/8
print('THIRTY DAILY RUNS, 31 October to 11 December: turn per pulse at 8 pulses divided by turn per pulse at 4')
for c in('kingston','marrakesh'):
    Z=[]
    for d in sorted(glob.glob(H+f'day_*_ibm_{c}')):
        J=json.load(open(d+'/job_clock.json')); S=J['S']; T=J['L_dt']*4e-3; C=np.load(d+'/raw_C.npz')
        Z.append([[mean(C[f'fin_{4*n+m}'],len(S))+1j*mean(C[f'fin_{4*n+2+m}'],len(S)) for m in(0,1)] for n in(0,1)])
    Z=np.array(Z); n=len(Z); M=Z.mean(0); S=np.array(S); a,b=turns(M); r=b/a; a1,b1=turns(Z[::2].mean(0)); a2,b2=turns(Z[1::2].mean(0)); K=big(a)
    print(f'\n{c}: {n} days, {len(S)} neighbors, pulse {T:.2f} microseconds')
    print('  neighbors that turn 2 to 14 degrees a pulse:',med(r[K])); print('  every neighbor:                             ',med(r))
    print('  chosen on odd days, read on even days:      ',med((b2/a2)[big(a1)])); print('  chosen on even days, read on odd days:      ',med((b1/a1)[big(a2)]))
    day=np.array([np.median((lambda p:p[1]/p[0])(turns(z))[K]) for z in Z]); print('  day by day, middle of the same neighbors: %.2f to %.2f'%(day.min(),day.max()))
    print('  a cause that lingers would give: light on for the whole pulse',f({t:grow(t,T,4,8) for t in(.5,1,2,5,10)}),'| light on for half of it',f({t:grow(t,T,4,8,.5) for t in(.5,1,2,5,10)}))
    q=[]
    for _ in range(1000): x,y=turns(Z[rng.integers(0,n,n)].mean(0)); q.append(abs(y)-abs(x))
    lo,hi=np.percentile(q,(.135,99.865),0); eg=(np.percentile(q,84,0)-np.percentile(q,16,0))/2; g=abs(b)-abs(a)
    say=lambda k:'; '.join('q%d %.1f to %.1f (change %.1f errors, signal left %.3f after the wait, %.3f after the pulses)'%(S[i],a[i],b[i],g[i]/eg[i],abs(M[1,0,i]),abs(M[1,1,i])) for i in np.where(k)[0]) or 'none'
    print('  by name, more turn a pulse at 8 by three errors:',say(g>3*eg)); print('  by name, less turn a pulse at 8 by three errors:',say(-g>3*eg))
    top=np.isin(np.arange(len(S)),np.argsort(-g)[:5]); print('  by name, the five largest rises, whatever their error:',say(top))
    for tau in(0,.5,1,2):
        s=np.arange(1,9)*1. if not tau else total(tau,T); o=[]
        for _ in range(200):
            z=np.array([[M[u,0],abs(M[u,1])*np.exp(1j*(np.angle(M[u,0])+np.radians(4*a*s[v]/s[3])))] for u,v in((0,3),(1,7))]); z=z+(rng.normal(size=z.shape)+1j*rng.normal(size=z.shape))/np.sqrt(2000*n); x,y=turns(z); o.append(np.median((y/x)[big(x)]))
        print('  test: a cause lasting %g us put in, the reader gives %.3f (%.3f to %.3f in 200 tries)'%(tau,np.median(o),*np.percentile(o,(2.5,97.5))))
    if c=='kingston': i=list(S).index(146); print('  q146 cannot be read: signal left after the wait alone %.3f, after four pulses %.3f, after eight %.3f, error about .004'%(abs(M[0,0,i]),abs(M[0,1,i]),abs(M[1,1,i])))
print('\n21 OCTOBER RUN: turn per pulse at 8 pulses divided by turn per pulse at 2. Neighbors chosen by their turn at 4 pulses, a separate reading')
for c in('fez','kingston','marrakesh'):
    J=json.load(open(R+f'job_ibm_{c}.json')); z=np.load(R+f'raw_ibm_{c}.npz'); S=J['S']; T=J['L_dt']*4e-3
    def g(mode,N): return sum(k*mean(np.concatenate([z['fin_%d'%i] for i,m in enumerate(J['meta']) if m['arm']=='S' and m.get('mode')==mode and m.get('N')==N and m.get('setting')==s]),len(S)) for k,s in((1,'XX'),(1j,'YY')))
    t={N:deg(g('M',N)*np.conj(g('D',N))) for N in(2,4,8)}; t4=2*t[2]+W(t[4]-2*t[2]); t8=2*t4+W(t[8]-2*t4); K=big(t4/4); r=(t8/8)/(t[2]/2)
    print('  %-9s %s | every neighbor %s | a cause lasting 2 us would give %.2f, with the light on for half the pulse %.2f'%(c,med(r[K]),med(r),grow(2,T,2,8),grow(2,T,2,8,.5)))
