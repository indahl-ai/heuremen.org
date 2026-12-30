# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
exec(open('~/repo/checks/reads_seat/rigetti_energy_currency.py').read().split("rng=np.random")[0])
import numpy as np
rng=np.random.default_rng(3)
for s in('one','two'):
    for w in[0.25,0.5,1,2,4,6]:
        h0=np.abs(H('zero',w)); r=np.abs(H(s,w))/h0; ok=h0>0.15; v=r[LINK[1]][ok[LINK[1]]]
        b=np.percentile([np.median(rng.choice(v,len(v))) for _ in range(4000)],[2.5,97.5]); print(s,w,'one link away: n',len(v),'middle %.3f [%.3f, %.3f]'%(np.median(v),*b),'down on',int((v<1).sum()))
