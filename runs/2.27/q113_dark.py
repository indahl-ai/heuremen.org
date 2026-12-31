# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,numpy as np
R=os.path.expanduser('~/repo/arxiv_one_readout/deciding_runs/'); J=json.load(open(R+'job_excitation_ibm_marrakesh.json')); i=J.get('info',J); M=i.get('meta') or J['meta']; z=np.load(R+'raw_excitation_ibm_marrakesh.npz'); S=list(i['S']); n=len(S); j=S.index(113)
bits=lambda a:np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:n]
print('q113, 8 pulses\' worth of wait, by setting and by what the 39 pulsed qubits were set to')
for N in(4,8):
    for s in('XX','YY'):
        for m in('D0','D1','M0','M1'):
            v=[1-2.*bits(z['fin_%d'%k])[:,j] for k,x in enumerate(M) if (x['mode'],x['N'],x['setting'])==(m,N,s)]
            if v: a=np.concatenate(v); print(' N %d %s %s %+.3f (%.3f) from %d shots, by circuit %s'%(N,s,m,a.mean(),a.std()/len(a)**.5,len(a),' '.join('%+.3f'%x.mean() for x in v)))
