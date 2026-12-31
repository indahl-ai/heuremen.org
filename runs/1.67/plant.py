# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np
r=np.random.default_rng(5); W=lambda x:(x+180)%360-180; N=20000
def ratio(K): a=np.degrees(np.angle(K[0,1]*np.conj(K[0,0]))); b=np.degrees(np.angle(K[1,1]*np.conj(K[1,0]))); return ((2*a+W(b-2*a))/8)/(a/4)
turn=-r.uniform(2,14,N); s4=r.uniform(.5,.85,N); s8=s4*r.uniform(.65,.85,N); p,q=r.uniform(0,2*np.pi,(2,N)); print('middle ratio, then the range that holds 68% of single neighbors')
for G in(1.,1.14):
    print('\nput in: turn per pulse at eight is %.2f times the turn at four'%G); K=np.array([[s4*np.exp(1j*p),.96*s4*np.exp(1j*(p+np.radians(4*turn)))],[s8*np.exp(1j*q),.93*s8*np.exp(1j*(q+np.radians(8*G*turn)))]])
    for L in(0,.01,.02,.05,.1,.24):
        for nm,o in(('left in',0),('taken out right',L)):
            x=ratio(K+(L-o)*(1+1j)+(r.normal(size=K.shape)+1j*r.normal(size=K.shape))/np.sqrt(120000)); print('  lean %.2f %-16s middle %.3f, single neighbors %.3f to %.3f'%(L,nm,np.median(x),*np.percentile(x,(16,84))))
