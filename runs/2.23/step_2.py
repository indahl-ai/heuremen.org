# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import numpy as np, ck22 as c
r=c.kick_ratio(); K=c.K; F=c.F['kicks']
out={84,86,144,13,15,111,113,115,119}
sg={q:F[str(q)]['k8']/K[str(q)][6] for q in r}
for lab,qs in (('as filed',list(r)),('shut and blank seats out',[q for q in r if q not in out])):
    v=np.array([r[q] for q in qs]); lo,hi=c.boot_med(v,1); print(lab,'n',len(v),'shrank',int((v<1).sum()),'middle %.3f [%.3f, %.3f]'%(np.median(v),lo,hi),'same direction',sum(sg[q]>0 for q in qs),'biggest ratio %.2f'%v.max())
al=[q for q in c.Q68 if str(q) in F and q not in out]; v=np.array([abs(F[str(q)]['k8'])/abs(K[str(q)][6]) for q in al]); print('every compared seat, including those whose later turn is under 1 degree: n',len(v),'shrank',int((v<1).sum()),'middle %.3f'%np.median(v))
