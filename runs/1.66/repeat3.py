# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import numpy as np
from ladder import Run
RS=[1051,1052,1053,1071,1072,1073,1101,1102,1103,1241,1242,1243]; R={r:Run('kingston',r) for r in RS}; aq=R[1051].aq
def one(r):
    x=R[r]; T=np.array([x.u(f'T20|{h}').mean(0) for h in'XY']); vT=np.array([x.u(f'T20|{h}').var(0)/len(x.u('T20|X')) for h in'XY']); A=[a for a in('K9','S19','SH9') if a+'|X' in x.L]
    P=np.array([[x.u(f'{a}|{h}').mean(0) for h in'XY'] for a in A]); v=np.array([[x.u(f'{a}|{h}').var(0)/len(x.u('T20|X')) for h in'XY'] for a in A])
    return (P.mean(0)-T).mean(0)-.002, np.sqrt((v.sum(0)/len(A)**2+vT).sum(0))/2
z={r:one(r) for r in RS}; up=[i for i in range(len(aq)) if all(min(R[r].u(f'T0|{h}').mean(0)[i] for h in'XY')>.8 and abs(R[r].u('T0|X').mean(0)[i]-R[r].u('T0|Y').mean(0)[i])<.12 for r in RS)]
print('9 readouts less the 20 us plain wait (0.4 us difference taken off as 0.2 points). Weaker test: plain waits fire early in the job.')
res=[]
for i in up:
    g=np.array([z[r][0][i] for r in RS]); e=np.array([z[r][1][i] for r in RS]); w=1/e**2; res.append((aq[i],(g*w).sum()/w.sum(),w.sum()**-.5,(g>0).sum(),g))
for q,m,s,n,g in sorted(res,key=lambda t:-t[1]): print(f'  q{q:<3} {100*m:+.1f}±{100*s:.1f} up {n}/12'+('  '+' '.join(f'{r}:{100*x:+.0f}' for r,x in zip(RS,g)) if q in(47,97,99) else ''))
