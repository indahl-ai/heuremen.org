# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os
import numpy as np
from scipy.stats import spearmanr
from scipy.optimize import linear_sum_assignment as lsa
D={'1':[],'2':[]};R={'1':[],'2':[]}
for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'shake_points.txt')):
    if l[0]=='#': continue
    k,b,d,f,h,_=l.split()
    (D if k=='dot' else R)[b].append((float(f),float(h)) if k=='dot' else (d,float(f)))
print('marks',{b:len(v) for b,v in D.items()},'table rows',{b:len(v) for b,v in R.items()})
def count(g,sd):
    days={}
    for b in '12':
        x=np.array([a for a,_ in D[b]])+(g.normal(0,sd,len(D[b])) if sd else 0); f=np.array([q[1] for q in R[b]]); i,j=lsa(abs(x[:,None]-f[None]))
        for a,c in zip(i,j): days.setdefault((R[b][c][0],b),[]).append((f[c],D[b][a][1]))
    s=[]
    for v in days.values():
        if len(v)>1: h=[q[1] for q in v]; s.append(0 if len(set(h))==1 or len({q[0] for q in v})==1 else np.sign(round(spearmanr([q[0] for q in v],h)[0],9)))
    return s.count(-1),s.count(1),s.count(0)
print('not shaken: harder when slower %d, other way %d, level %d'%count(None,0))
for sd in(.004,.02,.1):
    for seed in(1,2):
        g=np.random.default_rng(seed); r=np.array([count(g,sd) for _ in range(300)])
        print('beats shaken by %.3f a second, seed %d: '%(sd,seed)+' | '.join('%s %d to %d, middle %g'%(n,r[:,k].min(),r[:,k].max(),np.median(r[:,k])) for k,n in enumerate(('harder when slower','other way','level'))))
