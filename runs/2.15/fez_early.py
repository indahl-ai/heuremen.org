# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,numpy as np
D=os.path.expanduser('~/repo/arxiv_one_readout/deciding_runs/')
def exp(a,n): a=np.asarray(a,np.uint8); assert a.shape[1]==(n+7)//8; return np.array([1-2*((a[:,a.shape[1]-1-k//8]>>(k%8))&1).mean() for k in range(n)]),len(a)
for c in('kingston','marrakesh','fez'):
    J=json.load(open(D+f'job_count_ibm_{c}.json')); z=np.load(D+f'raw_count_ibm_{c}.npz'); S=J['info']['S']; n=len(S); H={}
    for i,m in enumerate(J['meta']): H.setdefault((m['mode'],m['N'],m['setting'][0]),[]).append(exp(z['fin_%d'%i],n))
    def arm(o,N):
        p=0;v=0;z_=[]
        for s in'XY': x=np.average([a for a,_ in H[o,N,s]],0,[t for _,t in H[o,N,s]]); t=sum(t for _,t in H[o,N,s]); p=p+x*x-(1-x*x)/t; z_.append(x)
        return p,np.hypot(*z_),1/np.sqrt(t)
    print(c,n,'neighbors')
    for N in sorted({k[1] for k in H if k[0]=='M'} & {k[1] for k in H if k[0]=='D'}):
        if not N: continue
        (pm,am,s),(pd,ad,_)=arm('M',N),arm('D',N); f=lambda i:-50*np.log(max(pm[i].mean(),1e-9)/max(pd[i].mean(),1e-9))/N; r=[np.percentile([f(g.integers(0,n,n)) for _ in range(4000)],[2.5,97.5]) for g in(np.random.default_rng(1),np.random.default_rng(2))]
        ok=(am>4*s)&(ad>4*s); k=-100*np.log(np.maximum(am,1e-3)/np.maximum(ad,1e-3))/N; e=100*s*np.sqrt(1/np.maximum(am,1e-3)**2+1/np.maximum(ad,1e-3)**2)/N; o=[i for i in np.argsort(-k) if ok[i]]
        print('  %2d pulses: whole group %.2f percent a pulse beyond the wait (%.2f to %.2f), seed 2 (%.2f to %.2f) | readable %d: lost more than the wait by 2 errors %d, less by 2 errors %d | most: %s'%(N,f(np.arange(n)),*r[0],*r[1],len(o),sum(k[i]>2*e[i] for i in o),sum(k[i]<-2*e[i] for i in o),', '.join('q%d %.1f'%(S[i],k[i]) for i in o[:5])))
