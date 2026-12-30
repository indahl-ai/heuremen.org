# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys,json,numpy as np
sys.dont_write_bytecode=True
H='~/repo/the_show/runs/2026-10-31-keystone'; sys.path.insert(0,H)
import keystone as K, analyze_keystone as A
g=np.random.default_rng(1)
def ci(v): return '%+.3f [%+.3f, %+.3f] n%d'%(np.median(v),*np.percentile([np.median(g.choice(v,len(v))) for _ in range(5000)],[2.5,97.5]),len(v))
for c in('kingston','marrakesh'):
    chip='ibm_'+c; keys=[tuple(k) for k in json.load(open(f'{H}/job_keystone_{chip}.json'))['keys']]; Z={l:np.load(f'{H}/raw_keystone_{chip}_{l}.npz') for l in 'AB'}
    S=[int(q) for q in K.table(chip)['S']]; P={(k[1],k[2]):[Z[l][f'fin_{keys.index(k)}'] for l in 'AB'] for k in keys if k[0]=='S'}; r=K.read_S(P,S,g)
    m,e=r['M']['kick'],r['ME']['kick']; print(c,'arms',sorted({k[0] for k in P}),'N',K.N_S)
    print('  not flipped, light less wait',ci(m),'| a quarter of it %.2f'%abs(np.median(m)/4)); print('  flipped, light less wait    ',ci(e)); print('  neighbor by neighbor, share of own turn left',ci(np.array(e/m)[abs(m)>1]))
