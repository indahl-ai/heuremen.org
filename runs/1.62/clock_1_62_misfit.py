# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.62, kingston q131: the misfit of every possible link frequency, waits alone, then waits and pulses together, runs 1201 to 1203. 2 January 2027, after seeing the data. Each angle carries its counting error and 3 degrees. One frequency and one turn a pulse for all three runs, each run with its own starting angles."""
from clock_1_62 import *
A=[angles('kingston',r) for r in(1201,1202,1203)]; i=A[0][0].index(131); D=[get(a,i,DARK) for a in A]; L=[get(a,i,LIT) for a in A]; P0=np.radians(np.arange(0,360,2)); R=np.arange(-180,180,2.)
def mis(p,e,model):
    ""
    w=1/(e**2+np.radians(3)**2); r=p.reshape((-1,)+(1,)*(model.ndim-1))-model; c=(w.reshape(r.shape[:1]+(1,)*(model.ndim-1))*np.exp(1j*r)).sum(0); m=np.angle(c); d=np.angle(np.exp(1j*(r-m))); return (w.reshape(r.shape[:1]+(1,)*(model.ndim-1))*d*d).sum(0)
dark=sum(mis(p,e,2*np.pi*1e-3*np.outer(t,F)) for n,t,p,e in D)
lit=np.array([sum(mis(p,e,(2*np.pi*1e-3*t*f)[:,None]+np.radians(np.outer(n,R))) for n,t,p,e in L) for f in F]); tot=dark+lit.min(1)
def low(c,k=8):
    o=[];z=c.copy()
    for _ in range(k): j=z.argmin(); o.append(j); z[abs(F-F[j])<20]=1e9
    return o
print(__doc__); print('\nwaits alone, 15 angles, 4 numbers fitted (11 left):'); [print('   %.1f kHz misfit %.1f'%(F[j],dark[j])) for j in low(dark)]
for s in(-1,1): j=np.where(abs(F-s*996.5)<25)[0]; k=j[dark[j].argmin()]; print('   nearest IBM\'s %.1f: %.1f kHz misfit %.1f'%(s*996.5,F[k],dark[k]))
print('waits and pulses, 30 angles, 8 numbers fitted (22 left):')
for j in low(tot):
    r=R[lit[j].argmin()]; w=w180(360*F[j]*2.176e-3); ch=w180(r-w); need=sorted([(ch+360*k)/(360*F[j]*1e-3) for k in range(-3,4)],key=abs)[:2]; print('   %.1f kHz misfit %.1f | one wait %.0f, one pulse %.0f, change %.0f | to be timing alone the pulse must differ by %s microseconds, %s%%'%(F[j],tot[j],w,r,ch,[round(float(x),3) for x in need],[round(float(100*x/2.18),1) for x in need]))
for s in(-1,1): j=np.where(abs(F-s*996.5)<25)[0]; k=j[tot[j].argmin()]; print('   nearest IBM\'s %.1f: %.1f kHz misfit %.1f'%(s*996.5,F[k],tot[k]))
