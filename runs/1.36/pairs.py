# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys,json,numpy as np
sys.dont_write_bytecode=True
H='~/repo/the_show/runs/2026-10-31-keystone'; sys.path.insert(0,H)
import keystone as K, analyze_keystone as A
g=np.random.default_rng(1)
def ci(v):
    b=np.percentile([np.median(g.choice(v,len(v))) for _ in range(4000)],[2.5,97.5]); return '%.4f [%.4f, %.4f] n%d'%(np.median(v),*b,len(v))
for c in('kingston','marrakesh'):
    chip='ibm_'+c; keys=[tuple(k) for k in json.load(open(f'{H}/job_keystone_{chip}.json'))['keys']]
    Z={l:np.load(f'{H}/raw_keystone_{chip}_{l}.npz') for l in 'AB'}
    pairs=[tuple(p) for p in K.table(chip)['pairs']]
    P={(k[1],k[2]):[Z[l][f'fin_{keys.index(k)}'] for l in 'AB'] for k in keys if k[0]=='P'}
    r=K.read_P(P,pairs,g); t=np.degrees(A.wrap(r['M']['phi']-r['D']['phi']))/K.N_P; d,m=r['D']['conc'],r['M']['conc']; k=d>0
    print(c,'pulses',K.N_P,'pairs',len(pairs))
    print('  turn per pulse, signed ',ci(t)); print('  turn per pulse, size   ',ci(abs(t)))
    print('  entanglement no light  ',ci(d),'| with light',ci(m))
    print('  loss, pair by pair (all)',ci(d-m),'| only pairs that had some',ci((d-m)[k]),'| gap of medians %.4f'%(np.median(d)-np.median(m)),'| fell in',int((m<d).sum()),'rose in',int((m>d).sum()))
