# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
# One line is changed for posting: this reads the wired pairs from kingston_pairs_points.txt. Ours reads the same pairs from IBM's full record.
""
import json, glob, statistics as st, random, math
B='~/repo/darkwave_daily'; random.seed(13)
def med(chip, key):
    per={}
    for f in sorted(glob.glob(f'{B}/day_*_{chip}/kick_table_*.json')):
        t=json.load(open(f))
        for q,v in t['kicks'].items():
            if v.get(key) is not None: per.setdefault(int(q),[]).append(v[key])
    return {q:st.median(v) for q,v in per.items()}, t['readout']
xy={}
for r in range(8):
    for i in range(16): xy[20*r+i]=(float(i),2.0*r)
E2={tuple(map(int,l.split())) for l in open('~/repo/papers/findings/recount_1.39/kingston_pairs_points.txt') if l[0]!='#'}
for q in range(156):
    if q not in xy:
        nb=[x for e in E2 if q in e for x in e if x!=q]; xy[q]=(xy[min(nb)][0],xy[min(nb)][1]+1.0)
def rk(v): o=sorted(range(len(v)),key=lambda i:v[i]); r=[0]*len(v); [r.__setitem__(i,j) for j,i in enumerate(o)]; return r
def sp(a,b):
    ra,rb=rk(a),rk(b); n=len(a); return 1-6*sum((x-y)**2 for x,y in zip(ra,rb))/(n*(n*n-1))
for key in ('coherence_kept','deg_per_readout'):
    K,R=med('ibm_kingston',key); M,_=med('ibm_marrakesh',key); R=[int(x) for x in R]
    qs=sorted(set(K)&set(M))
    pd=lambda a,b: math.hypot(xy[a][0]-xy[b][0],xy[a][1]-xy[b][1])
    cell={q:(min(sum(1 for e in R if pd(q,e)<=2.0+1e-9),3), 0 if min(pd(q,e) for e in R)<=1 else (1 if min(pd(q,e) for e in R)<=2 else 2)) for q in qs}
    a=[K[q] for q in qs]; b=[M[q] for q in qs]; obs=sp(a,b)
    groups={}
    for i,q in enumerate(qs): groups.setdefault(cell[q],[]).append(i)
    null=[]
    for _ in range(10000):
        bb=b[:]
        for g in groups.values():
            vals=[b[i] for i in g]; random.shuffle(vals)
            for i,v in zip(g,vals): bb[i]=v
        null.append(sp(a,bb))
    P=sum(n>=obs for n in null)/len(null)
    print(f'{key}: n={len(qs)}, Spearman kingston vs marrakesh {obs:+.3f}; geometry-preserving null mean {sum(null)/len(null):+.3f}, P(null>=obs) {P:.4f}; cells {len(groups)}')
