# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Does a neighbor keep turning once the light is off? Fez, 24 October 2026, counted 2 January 2027, defined after the data.
Every pulse here is followed by either nothing or one dark microsecond, and each has an equal wait to compare with. Turn = the wait's direction less the pulsed one's.
For each neighbor: y(N) = turn with the dark microsecond less turn without it, after N pulses. A turn that goes on in the dark makes y grow with N. A tail after the last pulse is the same at every N.
The growth is read from every pair of pulse counts, weighted by their errors, so a tail drops out. It is given as a share of the turn rate with the light on.
Range: 95%, percentile, shots redrawn in each circuit and neighbors redrawn, 1,000 times, seeds 3 and 4. Needs numpy. Argument 1 is the folder holding job_hebrew.json and the two raw files."""
import json,sys,numpy as np
D=sys.argv[1].rstrip('/')+'/'; M=json.load(open(D+'job_hebrew.json'))['meta']; Z=[np.load(D+'raw_hebrew_J%d.npz'%i) for i in (0,1)]
Q=[23,27,31,35,22,24,26,28,30,32,34]; N=[1,3,5,7,13]; T=1.66
def ones(z,a,n,s):
    i=[k for k,m in enumerate(M) if (m['kind'],m['arm'],m['N'],m['setting'])==('main',a,n,s)]; assert len(i)==1; b=z['fin_%d'%i[0]][:,:11]; return b.astype(int).sum(0),len(b)
CO=[{(a,n,s):ones(z,a,n,s) for a in ('M','D','MD','DD') for n in N for s in 'XY'} for z in Z]
def read(P):
    v=lambda a,n:(1-2*P[a,n,'X'][0]/P[a,n,'X'][1])+1j*(1-2*P[a,n,'Y'][0]/P[a,n,'Y'][1]); sh=P['M',1,'X'][1]; out=[]; err=[]
    for a,b in (('M','D'),('MD','DD')):
        t=[];e=[]
        for n in N:
            x,w=v(a,n),v(b,n); d=np.degrees(np.angle(w*np.conj(x))); g=t[-1]*n/N[len(t)-1] if t else d; d=d+360*np.round((g-d)/360)
            t.append(d); e.append(np.degrees(np.hypot(1/np.maximum(abs(x),1e-4),1/np.maximum(abs(w),1e-4))/np.sqrt(sh)))
        out.append(np.array(t)); err.append(np.array(e))
    rate=(out[0]*np.array(N)[:,None]/err[0]**2).sum(0)/((np.array(N)[:,None]/err[0])**2).sum(0)/T
    y=out[1]-out[0]; s2=err[0]**2+err[1]**2; a=b=0
    for i in range(5):
        for j in range(i): w=(N[i]-N[j])/(s2[i]*s2[j]); a=a+w*(y[i]-y[j]); b=b+w*(N[i]-N[j])
    g=a/b; w=1/s2; tail=(w*(y-g*np.array(N)[:,None])).sum(0)/w.sum(0); return rate,g,tail,y,np.sqrt(s2)
ALL={k:(CO[0][k][0]+CO[1][k][0],CO[0][k][1]+CO[1][k][1]) for k in CO[0]}; rate,g,tail,y,s=read(ALL)
def boot(P,seed,B=1000):
    r=np.random.default_rng(seed); o=[read({k:(r.binomial(n,c/n),n) for k,(c,n) in P.items()})[:3] for _ in range(B)]; return np.array(o),r
ci=lambda v:'%.0f%% to %.0f%%'%tuple(100*np.percentile(v,[2.5,97.5]))
print(__doc__); BO=[boot(ALL,sd) for sd in (3,4)]; C=[read(c) for c in CO]
print('\nneighbor: turn rate with the light on, degrees a microsecond | growth in the dark as a share of it | tail, degrees')
for k in np.argsort(-rate):
    b=BO[0][0]; print('  q%d  %.2f | %+.0f%% (%s) | %+.1f (%.1f to %.1f) | the two copies alone %+.0f%% %+.0f%%'%(Q[k],rate[k],100*g[k]/rate[k],ci(b[:,1,k]/b[:,0,k]),tail[k],*np.percentile(b[:,2,k],[2.5,97.5]),100*C[0][1][k]/C[0][0][k],100*C[1][1][k]/C[1][0][k]))
def tot(b,r): I=[r.integers(0,11,11) for _ in b]; return [x[1][i].sum()/x[0][i].sum() for x,i in zip(b,I)],[np.median(x[2][i]) for x,i in zip(b,I)]
R=[tot(*x) for x in BO]; print('all eleven added: %+.0f%% of the rate with the light on'%(100*g.sum()/rate.sum()),[ci(x[0]) for x in R],'| shots redrawn only',ci(BO[0][0][:,1].sum(1)/BO[0][0][:,0].sum(1)))
print('middle tail %.1f degrees'%np.median(tail),['%.1f to %.1f'%tuple(np.percentile(x[1],[2.5,97.5])) for x in R])
k=[i for i in range(11) if Q[i]!=27]; print('without q27, whose signal was nearly gone at 13 pulses: %+.0f%%'%(100*g[k].sum()/rate[k].sum()))
three=[Q.index(q) for q in (22,34,30)]; print('the three fastest added: %+.0f%%'%(100*g[three].sum()/rate[three].sum()),ci(BO[0][0][:,1][:,three].sum(1)/BO[0][0][:,0][:,three].sum(1)))
def plant(share,tl,seed):
    P=dict(ALL);
    for n in N:
        x=lambda a:(1-2*ALL[a,n,'X'][0]/ALL[a,n,'X'][1])+1j*(1-2*ALL[a,n,'Y'][0]/ALL[a,n,'Y'][1])
        t0=np.angle(x('D')*np.conj(x('M')))+np.radians(share*rate*n+tl); u=x('DD')/abs(x('DD'))*np.exp(-1j*t0)*abs(x('MD'))
        nn=ALL['MD',n,'X'][1]; P['MD',n,'X']=((1-u.real)/2*nn,nn); P['MD',n,'Y']=((1-u.imag)/2*nn,nn)
    b,_=boot(P,seed,300); v=b[:,1].sum(1)/b[:,0].sum(1); return '%+.0f%% (%s), middle tail %.1f'%(100*np.median(v),ci(v),np.median(b[:,2]))
for sh,tl in ((0,0),(.1,0),(1,0),(0,1)): print('planted growth %d%%, tail %d: read back'%(100*sh,tl),plant(sh,tl,9))
