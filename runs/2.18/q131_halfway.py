# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""q131 on kingston with the pulsed qubits halfway: did the dark change it? 7 October 2026 runs 1201 to 1203, counted 2 January 2027, defined after seeing the data.
One steady rate does not fit q131 there, so dark_wait_kingston.py leaves it out of that state's share. Here it is on its own.
Part 1 is the turn of each pulsed arm against its own no-pulse wait, with the size of the signal in both. A direction read off a very small signal means little.
Part 2 asks whether the halfway signal is the plain average of the same arm with the pulsed qubits at 0 and at 1, X and Y apart, from nothing but the table. No rate is fitted.
Part 3 is the same question for every neighbor watched, and for the wrong mixes as a check.
python3 q131_halfway.py dark_wait_kingston_arms.txt. Needs numpy."""
import sys,numpy as np
print(__doc__.split('\n')[0]); T={}
for l in open(sys.argv[1]).read().split('\n')[1:]:
    if l: r,a,q,x,ex,y,ey=l.split(); T[int(r),a,int(q)]=np.array([float(x),float(y)]),np.array([float(ex),float(ey)])
R=(1201,1202,1203); z=lambda r,a,q:T[r,a,q][0][0]-1j*T[r,a,q][0][1]; nm=lambda g,s,k:'K%d'%k if (g,s)==('S','0') else g+s+str(k)
ang=lambda c:np.degrees(np.angle(c)); q=131
print('\n1. q131, turn against its own wait, degrees (signal with pulses, signal in the wait)')
for s in '01H':
    for k in (2,4):
        for g,w,t in (('S','D','back to back'),('G','E','with dark   ')): print('   pulsed at %s, %d pulses %s'%({'H':'half'}.get(s,s),k,t),' | '.join('%4.0f (%.2f, %.2f)'%(ang(z(r,nm(g,s,k),q)*np.conj(z(r,g and w+s+str(k),q))),abs(z(r,nm(g,s,k),q)),abs(z(r,w+s+str(k),q))) for r in R))
def chi(q,w0=.5,arms=None):
    c=n=0
    for r in R:
        for g in 'SGDE':
            for k in (1,2,4):
                a=[nm(g,s,k) for s in '01H']
                if any((r,x,q) not in T for x in a) or (arms and g not in arms): continue
                (m0,e0),(m1,e1),(mh,eh)=[T[r,x,q] for x in a]; d=mh-w0*m0-(1-w0)*m1; v=eh**2+(w0*e0)**2+((1-w0)*e1)**2; c+=(d*d/v).sum(); n+=2
    return c,n
print('\n2. q131 halfway against the average of 0 and 1, X and Y, average of three runs')
for g,t in (('S','back to back'),('G','with dark'),('D','wait, short'),('E','wait, long')):
    for k in (1,2,4):
        if (1201,nm(g,'H',k),q) not in T: continue
        M=[np.mean([T[r,nm(g,s,k),q][0] for r in R],0) for s in '01H']; e=np.sqrt(sum(T[r,nm(g,'H',k),q][1]**2 for r in R))/3
        print('   %-13s %d: read %+.2f %+.2f | average of 0 and 1 %+.2f %+.2f | error of the reading %.2f %.2f | 0 alone %+.2f %+.2f | 1 alone %+.2f %+.2f'%(t,k,*M[2],*((M[0]+M[1])/2),*e,*M[0],*M[1]))
for t,a in (('all arms',None),('pulses back to back','S'),('pulses with dark','G'),('waits','DE')): c,n=chi(q,.5,a); print('   %s: squared misses in errors, added up, %.0f over %d readings'%(t,c,n))
b=np.arange(0,1.001,.01); cc=[chi(q,w)[0] for w in b]; i=int(np.argmin(cc)); ok=b[np.array(cc)<cc[i]+3.84]; print('   share of 0 that fits best: %.2f (%.2f to %.2f at 95%%)'%(b[i],ok[0],ok[-1]))
pred=lambda r,g,k:(z(r,nm(g,'0',k),q)+z(r,nm(g,'1',k),q))/2
print('   turn against the wait with two pulses, straight from the average of 0 and 1:',['%s %s'%(t,[int(round(ang(pred(r,g,2)*np.conj(pred(r,w,2))))) for r in R]) for g,w,t in (('S','D','back to back'),('G','E','with dark'))])
print('\n3. every neighbor watched: squared misses over readings, 1 is what the shot errors allow')
W=sorted({k[2] for k in T}); A={p:{w:chi(p,w) for w in (.5,1.,0.)} for p in W}
for w,t in ((.5,'half and half'),(1.,'as if all were at 0'),(0.,'as if all were at 1')):
    v={p:A[p][w][0]/A[p][w][1] for p in W}; print('   %-20s q131 %.2f | middle of %d neighbors %.2f | largest %.2f | past 1.5: %s'%(t,v[131],len(W),np.median(list(v.values())),max(v.values()),', '.join('q%d %.1f'%(p,v[p]) for p in sorted(v,key=lambda p:-v[p]) if v[p]>1.5)[:260]))
