# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, numpy as np
K='~/repo/the_show/runs/2026-10-31-keystone'; sys.path.insert(0,K)
import keystone as KS
for chip in ('ibm_kingston','ibm_marrakesh'):
    rec=json.load(open(f'{K}/job_keystone_{chip}.json')); S=[int(q) for q in rec['S']]; E=set(int(q) for q in rec['E']); n=len(S)
    hit={}
    for cp in ('A','B'):
        z=np.load(f'{K}/raw_keystone_{chip}_{cp}.npz'); ks=rec['keys']
        arr={tuple(k):z[f'fin_{i}'] for i,k in enumerate(ks) if f'fin_{i}' in z}
        def c(arm):
            x=KS.spect_expect([arr[('S',arm,'X')]],n); y=KS.spect_expect([arr[('S',arm,'Y')]],n)
            N=arr[('S',arm,'X')].shape[0]; return np.hypot(x,y), np.sqrt((1-x**2)/N), np.sqrt((1-y**2)/N)
        cm,sxm,sym=c('M'); cd,sxd,syd=c('D'); r=cm/np.maximum(cd,1e-3)
        s=np.sqrt(((sxm**2+sym**2)/np.maximum(cd,1e-3)**2+r**2*(sxd**2+syd**2)/np.maximum(cd,1e-3)**2)/2)
        z_=(r-1)/s; hit[cp]={S[i]:(round(float(r[i]),3),round(float(z_[i]),1),round(float(cd[i]),3)) for i in range(n) if cd[i]>0.05 and z_[i]>4}
        print(f'{chip} copy {cp}: protected > 4 sigma: '+', '.join(f'q{q} {v[0]} ({v[1]}s, idle {v[2]})' for q,v in sorted(hit[cp].items(),key=lambda kv:-kv[1][1])))
    both=sorted(set(hit['A'])&set(hit['B']))
    print(f'  {chip} protected in BOTH copies: {both}')
