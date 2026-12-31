# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
hi=[(0,.008,2.0),(1.2,5.1,5.9),(0,.30,2.8)]; lo=[(0,.007,2.5),(1.33,2.7,6.9),(0,.30,4.0),(6.6,20.4,4.3)]
L=lambda f,f0,w:(w/2/np.pi)/((f-f0)**2+(w/2)**2)
f=np.arange(1,8000)*.005
def one(c):
    def g(f0,w,r):
        s=L(f,f0,w); return (r/100)**2*s/(s.sum()*.005)
    return sum(g(*x) for x in c)
rng=np.random.default_rng(1)
for nm,c,T,R in (('high',hi,4089,2400),('low',lo,11290,1500)):
    B=one(c); print(nm,'f*P peak of the fitted sum at %.2f'%f[(f*B*(f>.6)*(f<6)).argmax()])
    for n in (2,1):
        N=B+2/(R*n); M=T//200
        for f0 in (2,3,5,7):
            out=[]
            for Q in (2,5,10):
                s=L(f,f0,f0/Q); s/=s.sum()*.005; W=s/N**2; v=1/(W*s).sum()/M; r3=100*(3*v**.5)**.5

                a=[(W*(N*rng.gamma(M,1/M,len(f))-N)).sum()/(W*s).sum() for _ in range(300)]
                p=[(W*((N+.01**2*s)*rng.gamma(M,1/M,len(f))-N)).sum()/(W*s).sum() for _ in range(300)]
                out.append('Q%d %.2f (dark scatter/formula %.2f, planted 1.0 reads %.2f)'%(Q,r3,np.std(a)/v**.5,100*np.mean(p)**.5))
            print('  %d counter(s), beat at %d a second, faintest swing at 3 sigma, in 100:'%(n,f0),'; '.join(out))
