# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,numpy as np
V=[x for x in json.load(open(os.path.expanduser('~/repo/checks/reads_seat/heat_sound/ibm_tug_rows.json'))) if x['run'] not in('901','902','903',901,902,903)]
g=np.random.default_rng(231); dg=lambda c:np.sign(c)*np.degrees(np.sqrt(np.abs(c)))
for c in ['six']+sorted({x['chip'] for x in V}):
    v=[x for x in V if x['chip']==c or(c=='six' and x['chip']!='phoenix')]; print(c,'runs',len(v))
    for t in('10','20','30','60'):
        u=[x for x in v if t in x['o']]; b=g.integers(0,len(u),(4000,len(u))); q=np.array([x['o'][t]['P_shared'] for x in u]); f=np.array([x['o'][t]['P_far'][0] for x in u]); m=q[b].mean(1); fm=f[b].mean(1); L=m[:,0]-m[:,1]
        s=np.array([x['o'][t]['ibm_shared'][:2]+x['o'][t]['shuffled_shared'][:2] for x in u]); S=s[b].sum(1)
        print(f"  {t} us runs {len(u)}: seen {dg(q[:,0].mean()):.1f} [{dg(np.percentile(m[:,0],2.5)):.1f}, {dg(np.percentile(m[:,0],97.5)):.1f}] IBM {dg(q[:,1].mean()):.1f} | seen less IBM in squared angle {'not zero' if np.percentile(L,2.5)>0 or np.percentile(L,97.5)<0 else 'zero inside'} | share nothing {dg(f.mean()):.1f} [{dg(np.percentile(fm,2.5)):.1f}, {dg(np.percentile(fm,97.5)):.1f}] | pair by pair on IBM {s[:,0].sum()/s[:,1].sum():.2f} [{np.percentile(S[:,0]/S[:,1],2.5):.2f}, {np.percentile(S[:,0]/S[:,1],97.5):.2f}], dealt {s[:,2].sum()/s[:,3].sum():.2f}")
