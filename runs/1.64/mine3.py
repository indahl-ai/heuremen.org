# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np
for c in ('kingston','marrakesh'):
    F=np.load(f'k_{c}.npz'); q,k,sw=F['q'],F['k'][0],F['sw'][0]; g=[(int(q[i]),round(float(k[i]),2),round(float(sw[i]),2)) for i in np.argsort(-k)[:7]]; print(c,'biggest gainers (name, kept, wait signal):',g)
    for cut in (0,.1,.15,.2,.25,.3,.4):
        r=sw>=cut; L=r&(k<.95); l=1-k; print('   wait signal at least %.2f: n %d, losers %d | net %.2f gross %.2f'%(cut,r.sum(),L.sum(),l[L].sum()/l[r].sum(),l[L].sum()/np.clip(l[r],0,None).sum()))
