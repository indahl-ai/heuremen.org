# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,glob,os,numpy as np
H=os.path.expanduser('~/repo/'); g=np.random.default_rng(7); med=np.median
HELD={'ibm_kingston':{84,86,144},'ibm_marrakesh':{84,86,144,13,15,113,115}}; HELD_F={'ibm_fez':{84,86,144},**HELD}
def pm(a,n):
    v=np.where(np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:n]==1,-1.,1.); assert set(np.unique(v))<={-1.,1.}; return v
def ci(x,f='%.3f'): x=np.asarray(x); b=[med(g.choice(x,len(x))) for _ in range(5000)]; return (f+' ['+f+', '+f+']')%(med(x),*np.percentile(b,[2.5,97.5]))
def arrow(xs,ys,n): return np.hypot(np.concatenate([pm(a,n) for a in xs]).mean(0),np.concatenate([pm(a,n) for a in ys]).mean(0))
def share(s0D,s0M,D,M):
    with np.errstate(all='ignore'): w=np.log(s0D/D); p=np.log(s0M/M)
    ok=np.isfinite(w)&np.isfinite(p); return med((w/p)[ok]), med(w[ok])/(med(w[ok])+med((p-w)[ok])), np.log(med(s0D)/med(D))/np.log(med(s0M)/med(M))
print('### 5.10'); Q=H+'arxiv_one_readout/reach_run/'
for c in('ibm_fez','ibm_kingston','ibm_marrakesh'):
    J=json.load(open(Q+f'job_reach_{c}.json')); z=np.load(Q+f'raw_reach_{c}.npz'); I=J['info']['layouts']
    def arm(l,mode,N):
        f=lambda s:[z[f'fin_{i}'] for i,k in enumerate(J['meta']) if (k['layout'],k['mode'],k['N'],k['setting'])==(l,mode,N,s)]
        return arrow(f('XX'),f('YY'),len(I[l]['S'])) if f('XX') else None
    n0=[(i,k) for i,k in enumerate(J['meta']) if k['N']==0]; start={}
    lays=sorted({k['layout'] for i,k in n0},key=str); print(c,'start arm labels',sorted({(str(k['layout']),k['mode']) for i,k in n0}))
    for l in lays:
        f=lambda s:[z[f'fin_{i}'] for i,k in n0 if k['layout']==l and k['setting']==s]
        nq=J['n_qubits']; assert l==-1
        for q_,v in enumerate(arrow(f('XX'),f('YY'),nq)): start.setdefault(q_,[]).append(v)
    q=np.concatenate([I[l]['S'] for l in range(3)]); d=np.concatenate([I[l]['d'] for l in range(3)]); D=np.concatenate([arm(l,'D',8) for l in range(3)]); M=np.concatenate([arm(l,'M',8) for l in range(3)]); st=np.array([np.mean(start.get(x,[np.nan])) for x in q])
    for lab,drop in(('every seat in',set()),('held out',HELD_F[c]|({111,119} if 'marr' in c else set()))):
        k=np.array([x not in drop for x in q])
        for nm,b in(('3 links',d==3),('8 or more',(d>=8)&(d<99))):
            i=np.where(k&b)[0]; own=i[np.isfinite(st[i])]
            def ways(i,own):
                w=np.log(med(st[own])/med(D[i])); e=-np.log(med(M[i]/D[i])); a=np.log(st[own]/D[own]); p=np.log(st[own]/M[own]); return med(a/p), med(a)/(med(a)+med(p-a)), w/(w+e)
            v=ways(i,own); bs=np.array([ways(g.choice(i,len(i)),g.choice(own,len(own))) for _ in range(3000)]); lo,hi=np.nanpercentile(bs,[2.5,97.5],axis=0)
            print(f'{c} | {lab} | {nm} | readings {len(i)}, own start on {len(own)} | kept {med(M[i]/D[i]):.3f} | share by name %.2f [%.2f, %.2f] | middle losses %.2f [%.2f, %.2f] | common start %.2f [%.2f, %.2f]'%tuple(x for t in zip(v,lo,hi) for x in t))
