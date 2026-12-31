# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""8.20: does the match with the radio hold without the third bright stretch (orbit 1557)? The first team filtered only above 530 keV (arXiv:1603.01169, page 7), and in that stretch its narrow bump sits below 530 (figure 1c, page 2). With the filter from 400 keV the first two stretches keep the shape and the third keeps extra light but loses the bump (page 18). Readings are the ones near.py printed. Defined after the data.
Run: python3 by_stretch.py near_out.txt"""
import sys,re,numpy as np
from scipy.stats import spearmanr
print(__doc__)
R=[]
for l in open(sys.argv[1]):
    m=re.match(r'\s*(\d+\.\d\d)\s+(-?\d+\.\d\d)\s+(\d+\.\d\d) \|\s+(\S+) \(\d+\) \|\s+(\S+) \(\d+\)',l)
    if m: R.append([float(x) for x in m.groups()])
R=np.array(R); print(len(R),'readings'); assert len(R)==30
N=np.digitize(R[:,0],[5.2,8.2,10.6,13.3]); names=['1554','1555','1556','1557','1558']
print('by orbit (split at the gaps between readings):',{names[i]:int((N==i).sum()) for i in range(5)})
def show(t,k,c):
    z=R[k&np.isfinite(R[:,c])]; r=spearmanr(z[:,1],z[:,c])[0]; o=[]
    for s in (1,2):
        g=np.random.default_rng(s); q=[]
        for _ in range(10000):
            i=g.integers(len(z),size=len(z))
            if len(set(i))>3: q.append(spearmanr(z[i,1],z[i,c])[0])
        o.append('%.2f to %.2f'%tuple(np.nanpercentile(q,[2.5,97.5])))
    g=np.random.default_rng(3); p=np.mean([spearmanr(g.permutation(z[:,1]),z[:,c])[0]>=r for _ in range(10000)])
    print('  %-34s %2d readings  %+.2f (redraws %s; seed 2 %s)  dealt at random this high %.3f'%(t,len(z),r,*o,p))
A=np.ones(len(R),bool)
for c,n in ((3,'17.6 GHz'),(4,'5 GHz')):
    print(n); show('all',A,c); show('without orbit 1557',N!=3,c)
    for i in range(5):
        z=R[(N==i)&np.isfinite(R[:,c])]
        print('  orbit %s alone: %d readings %s'%(names[i],len(z),'%+.2f'%spearmanr(z[:,1],z[:,c])[0] if len(z)>3 else 'too few'), ' '.join('%.2f:%.2f/%.2f'%(a[0],a[1],a[c]) for a in z))
print('Redraw ranges are the middle 95 in 100 and are not proven at these sizes. Neighbors in time are not independent, so the random-deal numbers are too small.')
