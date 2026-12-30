# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,os,numpy as np
D=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/ibm_kingston/run%d'); N=(1,2,3,4,6,9); G={n:[] for n in N}; R=set(); left=[]
for r in (1191,1192,1193):
    z=np.load(D%r+'_results.npz'); C={c['key']:c for c in json.load(open(D%r+'_meta.json'))['circuits']}
    last=lambda k: z[f"{k}__L{C[k]['n_looks']}"]
    c0=last('F0').mean(0); d=last('F1').mean(0)-c0; p=lambda k: (((last(k)-c0)*np.conj(d)).real/abs(d)**2).mean(0)
    m=z['K9|X__L5']; print(r,'middle reading holds',int(np.isfinite(m.real).all(0).sum()),'qubits | non-zero',int((np.nan_to_num(abs(m)).sum(0)>0).sum())); ok=(np.nan_to_num(abs(m)).sum(0)>0)
    R=set(np.where(ok)[0].tolist()); print('   q46 read:',46 in R,'| q47 read:',47 in R,'| read list starts',sorted(R)[:12])
    left.append(p('D09|X')[47])
    for n in N:
        for a,b in (('K','D0'),('S1','D1'),('SH','DH')):
            for h in 'XY': G[n].append(100*(p(f'{a}{n}|{h}')-p(f'{b}{n}|{h}'))[47])
for n in N: print(f'{n} readouts, {n*2.18:.1f} us: q47 {np.mean(G[n]):+.1f} points, {sum(x>0 for x in G[n])} of {len(G[n])} kept')
print('q47 left after the 19.6 us dark wait',np.round(left,2))
