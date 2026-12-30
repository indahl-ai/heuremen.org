# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,numpy as np
from math import comb
R=json.load(open('k32_rows.json')); N=('log-straight','curve','stretched','straight')
def exact(v):
    v=np.sort(v); n=len(v); k=(n+1)//2
    if n%2==0: g=np.random.default_rng(1); return np.percentile(np.median(v[g.integers(0,n,(400000,n))],1),[2.5,97.5])
    c=np.array([sum(comb(n,j)*(i/n)**j*(1-i/n)**(n-j) for j in range(k,n+1)) for i in range(1,n+1)]); return v[np.searchsorted(c,.025)],v[np.searchsorted(c,.975)]
for n in(24,32):
    for c in('kingston','aachen','boston','fez','marrakesh','phoenix','pittsburgh'):
        r=[x for x in R if x['chip']==c and x['n']==n]
        for ru in('whole','clock'):
            print(n,c,ru,len(r),'runs |',' | '.join('%s %.3f (%.3f to %.3f) under 1: %d'%(N[j],np.median(v),*exact(v),(np.array(v)<1).sum()) for j in range(4) for v in[[x[ru][j] for x in r]]))
v=[x['whole'][1] for x in R if x['chip']=='kingston' and x['n']==32]; print('kingston 32 curve, run by run',[(x['run'],round(x['whole'][1],3)) for x in R if x['chip']=='kingston' and x['n']==32])
w=np.array(v); print('same data, ten seeds of 4000 draws:',['%.3f to %.3f'%tuple(np.percentile(np.median(w[np.random.default_rng(s).integers(0,len(w),(4000,len(w)))],1),[2.5,97.5])) for s in range(10)])
