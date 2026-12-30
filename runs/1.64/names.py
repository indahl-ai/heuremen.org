# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,numpy as np,os,glob
H=os.path.expanduser('~/repo/'); bits=lambda a,n:np.unpackbits(a,axis=1)[:,::-1][:,:n]
for c in('kingston','marrakesh'):
    J=json.load(open(H+f'arxiv_one_readout/control_run/job_ibm_{c}.json')); z=np.load(H+f'arxiv_one_readout/control_run/raw_ibm_{c}.npz'); S=J['S']; E=J['E']
    def A(md,N):
        r=[1-2*np.concatenate([bits(z[f'fin_{i}'],117) for i,m in enumerate(J['meta']) if m['arm']=='S' and m['N']==N and m['mode']==md and m['setting']==st]).mean(0) for st in('XX','YY')]; return abs(r[0]+1j*r[1])
    oct_=A('M',4)/A('D',4)
    kc=[('CAL',a,st,N) for N in(4,8) for st in('X','Y') for a in('D','M')]; R4=[];R8=[];W=[]
    for d in sorted(glob.glob(H+f'the_show/runs/2026-10-31-darkwave-clock/day_*_ibm_{c}')):
        C=np.load(d+'/raw_C.npz'); assert json.load(open(d+'/job_clock.json'))['S']==S
        def zc(a,N): r=[1-2*bits(C[f'fin_{kc.index(("CAL",a,st,N))}'],117).mean(0) for st in'XY']; return abs(r[0]+1j*r[1])
        R4.append(zc('M',4)/zc('D',4)); R8.append(zc('M',8)/zc('D',8)); W.append(zc('D',4))
    R4,R8,W=map(np.array,(R4,R8,W)); m4,m8,w=np.median(R4,0),np.median(R8,0),np.median(W,0)
    p=json.load(open(H+f'arxiv_one_readout/control_run/backend_properties_ibm_{c}.json')); wires={q:set() for q in range(156)}
    for g in p['gates']:
        if len(g['qubits'])==2: a,b=g['qubits']; wires[a].add(b); wires[b].add(a)
    odd=R4[::2],R4[1::2]; o=np.argsort(m4)[:15]; ev,od=[np.median(x,0) for x in odd]
    print(f'\n{c}: {len(R4)} days; neighbors keeping under 0.95 at four pulses: {(m4<.95).sum()} of 117 (readable wait >=.2: {((m4<.95)&(w>=.2)).sum()}); typical {np.median(m4):.4f}')
    s=w>=.2; lo=np.where((ev<.95)&s)[0]; print('  picked on even days under .95:',len(lo),'; still under .95 on odd days:',(od[lo]<.95).sum(),'; under .95 in October:',(oct_[lo]<.95).sum())
    for i in o: q=S[i]; print(f'  q{q:<3d} kept {m4[i]:.3f} at 4, {m8[i]:.3f} at 8; days under .95: {(R4[:,i]<.95).sum()}/30; Oct {oct_[i]:.3f}; wait signal {w[i]:.2f}; wired to pulsed: {sorted(wires[q]&set(E))}')
    adj=np.array([bool(wires[q]&set(E)) for q in S]); L=(m4<.95)&(w>=.2); k,K,n=int((L&adj).sum()),int(adj.sum()),int(L.sum())
    from math import comb
    print('  wired to a pulsed qubit:',K,'of 117; of the losers',k,'of',n,'; chance of that many by draw %.3f'%(sum(comb(K,j)*comb(117-K,n-j) for j in range(k,min(n,K)+1))/comb(117,n)))
    loss=1-m4; r=w>=.2; o2=np.argsort(-loss*r); print('  share of all summed loss (readable, gains counted against) carried by the losers: %.2f; the other %d typical kept %.4f'%(loss[L].sum()/loss[r].sum(),(r&~L).sum(),np.median(m4[r&~L])))

    g=np.random.default_rng(1); sh=[(np.median(np.array([g.permutation(x) for x in R4]),0)<.95).sum() for _ in range(500)]; print('  names shuffled within each day: under .95 on the median',np.median(sh),'max',max(sh))
