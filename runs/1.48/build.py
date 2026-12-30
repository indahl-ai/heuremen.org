# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,numpy as np
R='~/repo/arxiv_one_readout/control_run/'; X=json.load(open('bell_rows.json')); Z=lambda t,l:np.exp(l+1j*np.radians(t)); cr=lambda a,b:np.corrcoef(a,b)[0,1]; w=lambda x:(x+180)%360-180
def singles(c):
    J=json.load(open(f'{R}iqjob_ibm_{c}.json')); z=np.load(f'{R}iqraw_ibm_{c}.npz'); M=J['meta']; S=J['S']; sq=lambda x:x.reshape(x.shape[0],-1); cal={'0':[],'1':[]}
    for i,m in enumerate(M):
        if m['arm']=='CAL': cal[str(m['state'])].append(sq(z[[k for k in z.files if k.endswith(f'_{i}') and not k.startswith('m')][0]]))
    c0,c1=[np.concatenate(cal[s]) for s in '01']; m0=c0.mean(0); d=c1.mean(0)-m0; sep=abs(d)/np.sqrt((abs(c0-m0)**2).mean(0)/2); q=np.array(S); A={}
    for i,m in enumerate(M):
        if m['arm']!='S': continue
        x=sq(z[f'fin_{i}']); assert x.shape[1]==len(S),x.shape; b=np.where(((x-m0[q])*np.conj(d[q])).real/abs(d[q])**2>.5,-1.,1.).mean(0); A.setdefault((m['mode'],m['N']),{}).setdefault(m['setting'][0],[]).append(b)
    H={k:np.mean(v['X'],0)+1j*np.mean(v['Y'],0) for k,v in A.items()}; r={n:H['M',n]/H['D',n] for n in (2,4,8)}; p2=np.angle(r[2]); p4=2*p2+np.angle(r[4]*np.exp(-2j*p2)); p8=2*p4+np.angle(r[8]*np.exp(-2j*p4)); kap=(2*p2+4*p4+8*p8)/84; cost=-(2*np.log(abs(r[2]))+4*np.log(abs(r[4])))/20; ok=(abs(H['D',0])>.7)&(sep[q]>3)&(abs(H['D',8])>.15); fade=np.log(abs(H['D',4])/abs(H['D',0]))
    return {s:(np.degrees(kap[i]),cost[i],fade[i]) for i,s in enumerate(S) if ok[i]}
g=np.random.default_rng(1); ci=lambda v:np.percentile([np.median(g.choice(v,len(v))) for _ in range(2000)],[2.5,97.5]).round(3).tolist()
for c in ('fez','kingston','marrakesh'):
    Q=singles(c); print(f"{c}: spectators read alone {len(Q)}, typical turn {np.median([abs(v[0]) for v in Q.values()]):.2f} deg/pulse")
    for d in ('control_run','pairs_repeat'):
        D={}
        for x in X:
            if x['job'][:2]==[d,c]:
                for i,p in enumerate(x['pairs']):
                    if p[0] in Q and p[1] in Q: D.setdefault(tuple(p),[]).append((2*x['t2'][i]+w(x['t4'][i]-2*x['t2'][i]),x['l4'][i],x['fade'][i]))
        P=[p for p in D if len(D[p])==2]; s=np.array([np.mean(D[p],0) for p in P]); kp=s[:,0]/4; ka=-np.array([Q[a][0]+Q[b][0] for a,b in P]); cp=-s[:,1]/4; ca=np.array([Q[a][1]+Q[b][1] for a,b in P]); fa=np.array([Q[a][2]+Q[b][2] for a,b in P]); obs=Z(s[:,0],s[:,1]); pre=Z(4*ka,-4*ca); fl=np.array([abs(Z(*D[p][0][:2])-Z(*D[p][1][:2])) for p in P]); tr=[]
        for _ in range(200): j=g.permutation(len(P)); B=np.array([Q[b][0] for a,b in P]); A_=np.array([Q[a][0] for a,b in P]); tr.append(cr(-(A_+B[j]),kp))
        sl=lambda i:np.sum(ka[i]*kp[i])/np.sum(ka[i]**2); n=len(P); b=np.percentile([sl(g.integers(0,n,n)) for _ in range(2000)],[2.5,97.5]).round(2).tolist()
        print(f"  {'same night' if d[0]=='c' else 'next day  '} pairs {n} | LIGHT turn: corr {cr(ka,kp):.3f}, slope {sl(np.arange(n)):.2f} {b}, miss {np.median(abs(kp-ka)):.2f} of {np.median(abs(kp)):.1f} deg/pulse, trap corr {np.mean(tr):.2f} | COST sum {np.median(ca):+.4f} pair {np.median(cp):+.4f} corr {cr(ca,cp):.2f} | TIME fade sum {np.median(fa):+.3f} pair {np.median(s[:,2]):+.3f} corr {cr(fa,s[:,2]):.2f}")
        print(f"             whole signal after 4 pulses, built from single qubits: miss {np.median(abs(obs-pre)):.3f} {ci(abs(obs-pre))} | light does nothing {np.median(abs(obs-1)):.3f} | pair copies differ {np.median(fl):.3f}")
