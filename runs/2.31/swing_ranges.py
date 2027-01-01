# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,json,numpy as np
V=[x for x in json.load(open(sys.argv[1])) if str(x['run']) not in('901','902','903')]
deg=lambda c:float(np.sign(c)*np.degrees(np.sqrt(abs(c))))
def rows(c): return [x for x in V if x['chip']==c or (c=='six' and x['chip']!='phoenix')]
for c in ['six']+sorted({x['chip'] for x in V}):
    print(c,'runs',len(rows(c)))
    for t in ('10','20','30','60'):
        u=[x for x in rows(c) if t in x['o']]; q=np.array([x['o'][t]['P_shared'] for x in u]); f=np.array([x['o'][t]['P_far'][0] for x in u]); s=[]
        for seed in (231,232):
            b=np.random.default_rng(seed).integers(0,len(u),(4000,len(u))); m=q[b].mean(1); g=m[:,0]-m[:,1]; lo,hi=np.percentile(g,[2.5,97.5]); a=[deg(k) for k in np.percentile(m[:,0],[2.5,97.5])]
            s.append(f"range {a[0]:.1f} to {a[1]:.1f}, {'above IBM' if lo>0 else 'below IBM' if hi<0 else 'IBM inside'}")
        print(f"  {t} us, runs {len(u)}: swing {deg(q[:,0].mean()):.1f}, IBM {deg(q[:,1].mean()):.1f} | {s[0]} | second seed {s[1]} | no shared neighbor {deg(f.mean()):.1f}")
print('ordinary qubits in the six kingston runs whose list was corrected:',{x['run']:x['n'] for x in V if x['chip']=='kingston' and str(x['run']) in ('941','942','943','971','972','973')})
