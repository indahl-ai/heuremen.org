# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json, math, random, statistics as st
P=json.load(open('~/repo/qia_leads/replies/evidence/ishibashi_distance/results_single_read_distance.json'))['per_qubit']
rows=P['2026-10-22-dose-repeat|ibm_fez|K10']
p=json.load(open('~/repo/heuremen.org/experiments/2026-10-22-dose-repeat/backend_properties_ibm_fez.json')) if __import__('os').path.exists('~/repo/heuremen.org/experiments/2026-10-22-dose-repeat/backend_properties_ibm_fez.json') else json.load(open('~/repo/heuremen.org/experiments/2026-10-21-control-run/backend_properties_ibm_fez.json'))
E={tuple(sorted(g['qubits'])) for g in p.get('gates',[]) if len(g.get('qubits',[]))==2}
xy={}
for r in range(8):
    for i in range(16): xy[20*r+i]=(float(i),2.0*r)
for q in range(156):
    if q in xy: continue
    nb=[x for e in E if q in e for x in e if x!=q]; xy[q]=(xy[min(nb)][0],xy[min(nb)][1]+1.0)
R=[0,53,63,89,100,103,123,129,138,149]
def dose(q): return sum(1 for r in R if math.hypot(xy[q][0]-xy[r][0],xy[q][1]-xy[r][1])<=2.0+1e-9)
rng=random.Random(7); out={}
for lab,f in (('0',lambda d:d==0),('1',lambda d:d==1),('2+',lambda d:d>=2)):
    v=[r['kick_pooled'] for r in rows if f(dose(r['q']))]
    m=[st.median(rng.choices(v,k=len(v))) for _ in range(2000)]; m.sort()
    out[lab]=(len(v),st.median(v),m[50],m[1949]); print(f'dose {lab}: n={len(v)} median {st.median(v):+.3f} [{m[50]:+.3f}, {m[1949]:+.3f}]')
c1=out['2+'][1]<out['1'][1]<out['0'][1]; c2=out['2+'][3]<0; c3=abs(out['0'][1])<=0.20
print('1 order', c1, '| 2 two-plus below zero', c2, '| 3 zero-bin near zero', c3)
print('OUTCOME:', 'CONFIRMED' if c1 and c2 and c3 else ('PARTIAL' if c1 else 'NOT CONFIRMED'))
