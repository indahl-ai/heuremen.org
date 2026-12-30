# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,numpy as np
K=json.load(open('~/repo/the_show/runs/2026-10-31-keystone/committed_kicks_ibm_marrakesh.json'))['kicks_deg_per_readout']
F=json.load(open('~/repo/the_show/runs/2026-10-31-keystone/fresh_kicks_ibm_marrakesh.json'))['kicks']
qs=sorted((int(q) for q in K if q in F)); a={q:K[str(q)][6] for q in qs}; b={q:F[str(q)]['k8'] for q in qs}; w={q:K[str(q)][2]-K[str(q)][1] for q in qs}; coh={q:F[str(q)]['cohD8'] for q in qs}
r={q:abs(b[q])/abs(a[q]) for q in qs}; TURNS={96,113}
steady=[q for q in qs if abs(a[q])>=1 and w[q]<abs(a[q])]
def show(lab,s):
    v=np.array([r[q] for q in s]); out=[]
    for seed in (1,2):
        g=np.random.default_rng(seed); out.append(np.percentile([np.median(v[g.integers(0,len(v),len(v))]) for _ in range(5000)],[2.5,97.5]).round(3).tolist())
    print('%s: %d neighbors, %d smaller, %d larger, middle %.3f, 95%% by neighbor %s %s'%(lab,len(s),(v<1).sum(),(v>=1).sum(),np.median(v),*out))
show('everyone',qs); show('at least 1 degree in October',[q for q in qs if abs(a[q])>=1]); show('steady in October',steady)
show('steady, q96 and q113 aside',[q for q in steady if q not in TURNS]); show('steady, aside, later turn at least 1 degree',[q for q in steady if q not in TURNS and abs(b[q])>=1])
show('steady, aside, later turn at least 1 degree, five once-held aside',[q for q in steady if q not in TURNS|{13,15,84,86,115} and abs(b[q])>=1])
print('larger, by name (October turn, its 95% width, later turn, later signal):')
for q in qs:
    if r[q]>=1: print('  q%d %.1f width %.1f, then %.1f, signal %.2f%s%s'%(q,a[q],w[q],b[q],coh[q],', steady in October' if q in steady else '',', under 1 degree in October' if abs(a[q])<1 else ''))
print('signal on 31 Oct: middle of all %.2f; larger ones %.2f; steady ones %.2f'%tuple(np.median([coh[q] for q in s]) for s in (qs,[q for q in qs if r[q]>=1],steady)))
