# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,os,numpy as np
D=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/ibm_kingston/run%d')
for r in (1191,1192,1193):
    z=np.load(D%r+'_results.npz'); C={c['key']:c['n_looks'] for c in json.load(open(D%r+'_meta.json'))['circuits']}; K=['F0','F1']+[f'{a}|{h}' for a in('T0','K9','S19','SH9','D09','D19','DH9') for h in 'XY']
    np.savez_compressed(f'data/run{r}_final.npz',**{k.replace('|','_'):z[f'{k}__L{C[k]}'].astype(np.complex64) for k in K})
