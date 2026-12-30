# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys; sys.path.insert(0,'~/work/check_f/logic'); import held
import json,os,numpy as np
D=os.path.expanduser('~/repo/arxiv_one_readout/deciding_runs/'); bit=lambda a,k:(a[:,a.shape[1]-1-k//8]>>(k%8))&1; rng=np.random.default_rng(81)
t=np.array([[1],[0],[0],[0]],np.uint8); assert 1-2*bit(t,0).mean()==.5
for c in('kingston','marrakesh','fez'):
    J=json.load(open(D+'job_count_ibm_%s.json'%c)); z=np.load(D+'raw_count_ibm_%s.npz'%c); S0=J['info']['S']; keep=[k for k,q in enumerate(S0) if not held.out(c,q)]; S=np.array([S0[k] for k in keep]); held.stop(c,S); H={}
    for i,m in enumerate(J['meta']):
        v=np.array([1-2*bit(z['fin_%d'%i],k).mean() for k in keep]); assert abs(v).max()<=1; H.setdefault((m['mode'],m['N'],m['setting'][0]),[]).append(v); ns=len(z['fin_%d'%i])
    A={(o,N):np.mean(H[o,N,'X'],0)+1j*np.mean(H[o,N,'Y'],0) for o in'DM' for N in(9,27,81)}; a0=abs(np.mean(H['D',0,'X'],0)+1j*np.mean(H['D',0,'Y'],0)); s=1/np.sqrt(ns*len(H['D',9,'X'])); n=len(S)
    L=lambda x:np.maximum(abs(x),1e-3); jit=lambda x:x+s*(rng.normal(size=n)+1j*rng.normal(size=n))
    both={N:(abs(A['M',N])>4*s)&(abs(A['D',N])>4*s) for N in(9,27,81)}; same=np.all([abs(A['D',N])>4*s for N in(9,27,81)],0); cost=lambda B,N:-np.log(L(B['M',N])/L(B['D',N]))/N*100
    def ci(f): b=[]; [b.append(f({k:jit(x) for k,x in A.items()},rng.integers(0,n,n))) for _ in range(3000)]; return np.nanpercentile(b,[2.5,97.5])
    print('\n%s: %d neighbors, held seats out; percent a pulse beyond the wait'%(c,n))
    for nm,mk in(('readable with and without light',both),('same names, picked on the wait alone',{N:same for N in both}),('everybody',{N:np.ones(n,bool) for N in both})):
        f=lambda N:(lambda B,i:np.median(cost(B,N)[i][mk[N][i]])); all_=np.arange(n); print('  %s: '%nm+' | '.join('%d pulses %.2f [%.2f, %.2f] n %d, light costs %d of them'%(N,f(N)(A,all_),*ci(f(N)),mk[N].sum(),(cost(A,N)[mk[N]]>0).sum()) for N in(9,27,81)))
        j=mk[9]&mk[81]; g=lambda B,i:np.median((cost(B,81)-cost(B,9))[i][j[i]]); print('     81 less 9, same names: %+.2f [%+.2f, %+.2f] n %d'%(g(A,all_),*ci(g),j.sum()))
    P=lambda B,o,N,i:np.sqrt(max((abs(B[o,N][i])**2).mean()-2*s*s,1e-9)); print('  whole group, noise off: '+' | '.join('%d: %.2f'%(N,-np.log(P(A,'M',N,all_)/P(A,'D',N,all_))/N*100) for N in(9,27,81)))
    print('  the wait itself, percent a pulse: at 9 %.1f, at 27 %.1f'%tuple(np.median(-np.log(L(A['D',N])/a0))/N*100 for N in(9,27)))
    e=s*np.sqrt(1/L(A['M',27])**2+1/L(A['D',27])**2)/27*100; k=cost(A,27); o=[i for i in np.argsort(-k) if both[27][i]]; print('  by name at 27, light costs more than 2 errors: %d of %d, gains more than 2: %d; most:'%(sum(k[i]>2*e[i] for i in o),len(o),sum(k[i]<-2*e[i] for i in o)),', '.join('q%d %.1f (%.1f)'%(S[i],k[i],e[i]) for i in o[:5]))
