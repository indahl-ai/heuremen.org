# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys; sys.path.insert(0,'~/work/check_f/logic'); import held

import json,os,numpy as np
D=os.path.expanduser('~/repo/arxiv_one_readout/deciding_runs/'); bit=lambda a,k:(a[:,a.shape[1]-1-k//8]>>(k%8))&1
wr=lambda a:(a+np.pi)%(2*np.pi)-np.pi
for c in('fez','kingston','marrakesh'):
    J=json.load(open(D+'job_count_ibm_%s.json'%c)); z=np.load(D+'raw_count_ibm_%s.npz'%c); S0=J['info']['S']; keep=[k for k,q in enumerate(S0) if not held.out(c,q)]; S=[S0[k] for k in keep]; held.stop(c,S); H={}
    for i,m in enumerate(J['meta']):
        a=z['fin_%d'%i]; H[m['mode'],m['N'],m['setting'][0],m['copy']]=np.array([1-2*bit(a,k).mean() for k in keep]); ns=a.shape[0]
    h=lambda o,n,k:H[o,n,'X',k]+1j*H[o,n,'Y',k]; cp=sorted({k[3] for k in H}); NN=sorted({k[1] for k in H if k[1]})
    A={(o,n):np.mean([h(o,n,k) for k in cp],0) for o in 'DM' for n in NN if (o,n,'X',cp[0]) in H}; s=1/np.sqrt(ns*len(cp))
    g=np.radians(np.arange(-60,60.01,.02)); rat={n:A['M',n]*np.conj(A['D',n]) for n in NN}; w={n:abs(A['M',n])*abs(A['D',n]) for n in NN}
    er={n:s*np.sqrt(1/np.maximum(abs(A['M',n]),1e-3)**2+1/np.maximum(abs(A['D',n]),1e-3)**2) for n in NN}
    def fit(ns_):
        L=sum(((wr(np.angle(rat[n])[:,None]-n*g[None]))/er[n][:,None])**2 for n in ns_); j=L.argmin(1); k=g[j]; e=1/np.sqrt(sum((n/er[n])**2 for n in ns_)); return k,e,L.min(1)
    k,e,chi=fit([1,3,9,27]); rng=np.random.default_rng(1)
    print('\n%s: %d neighbors, %d shots x %d copies, counts %s'%(c,len(S),ns,len(cp),NN))
    k9,e9,_=fit([1,3,9])
    for n,kk,ee in((27,k9,e9),(54,k,e),(81,k,e)):
        ok=(abs(A['M',n])>4*s)&(abs(A['D',n])>4*s)&(n*ee<np.radians(40)); dv=wr(np.angle(rat[n])-n*kk); sg=np.sqrt(er[n]**2+(n*ee)**2); land=abs(dv)<2*sg
        big=ok&(abs(n*kk)>np.radians(30)); fl=lambda q:(abs(wr(np.angle(rat[n])-q))<2*sg)
        sh=np.mean([(fl(n*rng.permutation(kk[ok])[np.cumsum(ok)-1])&ok).sum() for _ in range(300)])
        print(' %2d pulses: readable %3d of %d | on the line %3d | if no more turn after 9: %3d | if no turn: %3d | names shuffled: %.0f || foretold over 30 deg: %d, on the line %d, no turn %d'%(n,ok.sum(),len(S),(land&ok).sum(),(fl(9*kk)&ok).sum(),(fl(0*kk)&ok).sum(),sh,big.sum(),(land&big).sum(),(fl(0*kk)&big).sum()))

    P=lambda o,n:(abs(A[o,n])**2-2*s*s*0.5*2).mean()
    print('  kept of the matching wait (whole group, noise off):',' '.join('%d: %.3f'%(n,np.sqrt(max(P('M',n),0)/P('D',n))) for n in NN))
