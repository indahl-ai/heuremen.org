# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,numpy as np,os,sys
A='~/repo/arxiv_one_readout/'; B=lambda a,n:np.unpackbits(a,axis=1)[:,::-1][:,:n]
tot={0:[0,0],1:[0,0]}
for c in('fez','kingston','marrakesh','pittsburgh'):
    J=json.load(open(A+f'deciding_run/job_ibm_{c}.json')); z=np.load(A+f'deciding_run/raw_ibm_{c}.npz'); S=np.array(J['S']); M=J['meta']; h={84,86,144}|({13,15,111,113,115,119} if c=='marrakesh' else set())
    P={}
    for i,m in enumerate(M): P.setdefault((m['mode'],m['N'],m['quad']),[]).append(B(z[f'fin_{i}'],len(S)))
    G=lambda q,N:(lambda x,y:(x+1j*y,1/np.sqrt(sum(len(a) for a in P[q,N,'X']))))(*[2*np.concatenate(P[q,N,w]).mean(0)-1 for w in 'XY'])
    Ns=sorted({m['N'] for m in M}); n=min(x for x in Ns if x>0) if 2 not in Ns else 2
    a,e=G('M0',n); b,f=G('D',n); t=np.degrees(np.angle(a*np.conj(b))); er=np.degrees(np.sqrt((e/abs(a))**2+(f/abs(b))**2)); s=np.sign(np.median(t)); keep=~np.isin(S,list(h))
    for o in(0,1):
        k=(abs(t)>3*er)&(keep if o else True); u=int((np.sign(t[k])==s).sum()); tot[o][0]+=u; tot[o][1]+=int(k.sum()); print(c,'counts',Ns,'pulses',n,'left out' if o else 'everyone','past 3 errors %d, usual way %d'%(k.sum(),u),'other way',[int(q) for q in S[k&(np.sign(t)!=s)]])
print('all four: everyone %d of %d, left out %d of %d'%(*tot[0],*tot[1]))
os.environ['HELD']='0'; sys.path.insert(0,'~/work/check_c/last_ride/logic/sweep'); sys.dont_write_bytecode=True; import bell
from collections import defaultdict; T=defaultdict(list)
for a in bell.JB:
    x=bell.one(a)
    for p,t in zip(x['pairs'],x['t1']): T[a[1],tuple(map(int,p))].append(round(float(t),1))
for k,v in T.items():
    if len(v)==4 and min(map(abs,v))>=8: print('1.37 one lit',k,v)
