# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,collections,numpy as np
D=os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-22-dd-run/')
W=[81,88,86,93,98,96,150,139,116,124,136,112,87,107]
j=json.load(open(D+'job_dd_ibm_kingston.json')); z=np.load(D+'raw_dd_ibm_kingston.npz'); acc=collections.defaultdict(list)
for i,m in enumerate(j['meta']):
    b=np.unpackbits(np.asarray(z[f'fin_{i}'],np.uint8),axis=1)[:,::-1][:,:156]; acc[m['dd'],m['mode'],m['N'],m['setting'][0]].append((1-2*b.mean(0),len(b)))
def sig(d,mo,N,q):
    v=[np.mean([a[q] for a,_ in acc[d,mo,N,s]]) for s in 'XY']; n=sum(k for _,k in acc[d,mo,N,'X']); s=np.hypot(*v); return s,np.sqrt((1-s*s/2)/n)
for q in W:
    o=[]
    for N in (2,4,8,16):
        for d in ('off','on'):
            a,ea=sig(d,'M',N,q); b,eb=sig(d,'D',N,q); o.append(f'{N} pulses flips {d}: {a/b:.3f} ({a/b*np.hypot(ea/a,eb/b):.3f}), wait {b:.2f}')
    print('q%d | '%q+' | '.join(o))
