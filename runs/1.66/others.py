# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,os,glob,re,numpy as np
from concurrent.futures import ProcessPoolExecutor
D=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/ibm_kingston/run%d')
def one(r):
    if not os.path.exists(D%r+'_results.npz'): return r,None,'no file'
    z=np.load(D%r+'_results.npz'); m=json.load(open(D%r+'_meta.json')); C={c['key']:c for c in m['circuits']}
    last=lambda k: z[f"{k}__L{C[k]['n_looks']}"]
    if 'T20|X' not in C or 'T0|X' not in C: return r,None,'no 20 us wait'
    c0=last('F0').mean(0); d=last('F1').mean(0)-c0; p=lambda k: (((last(k)-c0)*np.conj(d)).real/abs(d)**2).mean(0)[m['all_q'].index(47)]
    if min(p('T0|X'),p('T0|Y'))<.75: return r,None,'q47 not up'
    K=[f'{a}9|{h}' for a in('K','S1','SH') for h in 'XY' if f'{a}9|{h}' in C]
    if not K: return r,None,'no 9-readout train'
    w=np.mean([p('T20|X'),p('T20|Y')]); return r,(m['start_time'][:16],100*(np.mean([p(k) for k in K])-w),w,len(K)),''
if __name__=='__main__':
    R=[1051,1052,1053,1071,1072,1073,1101,1102,1103,1171,1172,1173,1191,1192,1193,1201,1211,1241,1242,1243,1251,1261,1291]
    with ProcessPoolExecutor(5) as X:
        for r,v,why in X.map(one,R): print(r,why if v is None else '%s  q47 %+.1f points | left after 20 us dark %.2f | %d trains'%v)
