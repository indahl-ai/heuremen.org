# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, numpy as np
from scipy.stats import rankdata
R=np.array([[float(x) for x in l.split()] for l in open(sys.argv[1]) if l.strip() and l[0]!='#'])
d=np.hypot(R[:,0],R[:,1]); t=R[:,2]; rho=lambda a,b: np.corrcoef(rankdata(a),rankdata(b))[0,1]
print('arXiv:2403.01312, page 3, figure 2a:',len(t),'pieces, middle',np.median(t),'highest',t.max(),'lowest',t.min())
r=rho(d,t); print('rank link of lifetime with distance %.2f'%r)
rt,rd=rankdata(t),rankdata(d); rt=(rt-rt.mean())/rt.std(); rd=(rd-rd.mean())/rd.std()
for s in (1,2):
    g=np.random.default_rng(s); n=sum(abs((g.permuted(np.tile(rt,(10000,1)),axis=1)@rd)/len(t)).__ge__(abs(r)-1e-9).sum() for _ in range(10))
    print('  shuffled 100,000 times, seed',s,': as strong either way',n,'times, %.1f in 100'%(n/1000))
for c in (45,60,75,90,105): print('cut at',c,'mm: inside',(d<=c).sum(),'pieces, middle',np.median(t[d<=c]),'; outside',(d>c).sum(),'pieces, middle',np.median(t[d>c]))
print('by distance:',', '.join('%d mm %d'%(a,b) for a,b in sorted(zip(d,t))))
