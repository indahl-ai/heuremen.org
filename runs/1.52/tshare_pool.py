# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys; sys.path.insert(0,'~/work/check_f/logic'); import held

import json,os,numpy as np
R=os.path.expanduser('~/repo/arxiv_one_readout/'); rng=np.random.default_rng(5); bit=lambda a,k:(a[:,a.shape[1]-1-k//8]>>(k%8))&1
RUNS={'fez':['length_run','length_repeat/r2/fez'],'kingston':['length_run','length_repeat','length_repeat/r2/kingston'],'marrakesh':['length_run']}
for c,ds in RUNS.items():
    T=[]; E0=None
    for d in ds:
        J=json.load(open(R+d+'/job_ibm_%s.json'%c)); z=np.load(R+d+'/raw_ibm_%s.npz'%c); E=J['E']; E0=E0 or E; assert E==E0; keep=[k for k,q in enumerate(E) if not held.out(c,q)]; held.stop(c,[E[k] for k in keep])
        for L in('L1','L2'):
            p={}
            for N in(4,8):
                for md in'DM':
                    a=np.concatenate([z['efin_%d'%i] for i,m in enumerate(J['meta']) if m['arm']=='B' and m['N']==N and m['length']==L and m['mode']==md]); x=np.array([bit(a,k).mean() for k in keep]); p[N,md]=(x,np.sqrt(x*(1-x)/len(a)))
            T.append((d,L,p))
    n=len(keep)
    def go(sel,st,i,noise):
        w=l=0
        for d,L,p in T:
            if L in sel:
                v={k:st(np.clip(x+(rng.normal(0,e) if noise else 0),1e-3,1)[i]) for k,(x,e) in p.items()}; w+=np.log(v[8,'D']/v[4,'D']); l+=np.log(v[8,'M']/v[4,'M'])
        return w/l
    for nm,sel in(('longer pulse',('L1',)),('shorter pulse',('L2',)),('both',('L1','L2'))):
        for sn,st in(('middle',np.median),('average',np.mean)):
            b=np.array([go(sel,st,rng.integers(0,n,n),1) for _ in range(4000)]); print('%s %s, %d runs, %d qubits, %s: %.2f [%.2f, %.2f], over half in %.3f'%(c,nm,len(ds),n,sn,go(sel,st,np.arange(n),0),*np.percentile(b,[2.5,97.5]),(b>.5).mean()))
    big=[]
    for k in range(n):
        w=sum(np.log(p[8,'D'][0][k]/p[4,'D'][0][k]) for _,_,p in T); l=sum(np.log(p[8,'M'][0][k]/p[4,'M'][0][k]) for _,_,p in T); s=np.sqrt(sum((cf*p[key][1][k]/p[key][0][k])**2 for _,_,p in T for key,cf in(((8,'D'),2),((4,'D'),2),((8,'M'),1),((4,'M'),1)))); big.append((E0[keep[k]],-w,-(l-w),(-(2*w-l))/s))
    print('  by qubit, all runs: waiting took more on %d of %d; clear by 2 errors: waiting %d, light %d'%(sum(b[1]>b[2] for b in big),n,sum(b[3]>2 for b in big),sum(b[3]<-2 for b in big)),'| most light:',[('q%d'%q,round(w,3),round(li,3)) for q,w,li,_ in sorted(big,key=lambda b:b[3])[:4]])
