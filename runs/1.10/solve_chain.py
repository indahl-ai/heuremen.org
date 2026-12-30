# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import os,sys,json,collections
import numpy as np
sys.path.insert(0,os.path.expanduser('~/work/seat/ladder')); from shut_seats import is_open
HELD={'marrakesh':{111,113,115,119}}; B=os.path.expanduser('~/repo/arxiv_one_readout/'); bits=lambda a,k:((a[:,a.shape[1]-1-k//8]>>(k%8))&1); rng=np.random.default_rng(5); FALL={'fez':.0255,'kingston':.0219,'marrakesh':.0341}; ALL=collections.defaultdict(list)
for d,c in (('control_run','fez'),('dose_repeat','fez'),('control_run','kingston'),('control_run','marrakesh')):
    J=json.load(open(B+d+'/job_ibm_%s.json'%c)); z=np.load(B+d+'/raw_ibm_%s.npz'%c); S=J['S']; adj=collections.defaultdict(set)
    for g in json.load(open(B+'pairs_repeat/pairs_backend_properties_ibm_%s.json'%c))['gates']:
        if len(g['qubits'])==2: a,b=g['qubits']; adj[a].add(b); adj[b].add(a)
    def dist(s):
        q={s:0}; f=[s]
        for u in f:
            for v in adj[u]:
                if v not in q: q[v]=q[u]+1; f.append(v)
        return q
    def arrow(arm,K,N):
        A=[];n=0
        for md in 'DM':
            v=[]
            for st in 'XY':
                a=np.concatenate([z['fin_%d'%i] for i,m in enumerate(J['meta']) if m['arm']==arm and m['mode']==md and m['N']==N and m['K']==K and m['setting'][0]==st]); n=len(a); v.append(np.array([1-2*bits(a,k).mean() for k in range(len(S))]))
            A.append(v[0]+1j*v[1])
        r=A[1]/A[0]; return np.angle(r),-np.log(abs(r)),np.sqrt((1/abs(A[0])**2+1/abs(A[1])**2)/n)
    D=[dist(e) for e in J['K10']]; t,l,e=arrow('C',10,8); run=c+(' next day' if d=='dose_repeat' else ''); seat={1:[],2:[]}
    for k,q in enumerate(S):
        w=[x.get(q,99) for x in D if x.get(q,99)<=4]
        if len(w)==1 and w[0] in seat and is_open('ibm_'+c,q) and q not in HELD.get(c,set()) and e[k]<.2: seat[w[0]].append((q,t[k],l[k],e[k]))
    print('\n#### '+run)
    m={}
    for s in (1,2):
        x=np.array([r[2] for r in seat[s]])/8*100; b=[np.mean(rng.choice(x,len(x))) for _ in range(4000)]; m[s]=(x.mean(),np.array(b)); print(' seat %d, %d names: loss a pulse %+.2f in 100 [%+.2f, %+.2f]'%(s,len(x),x.mean(),*np.percentile(b,[2.5,97.5]))); ALL[s].append(x)
    g=m[1][1]-m[2][1]; print(' SOUND\'S BITE, first less second: %+.2f in 100 a pulse [%+.2f, %+.2f]'%(m[1][0]-m[2][0],*np.percentile(g,[2.5,97.5])))
    for q,a,b,er in seat[2]:
        if abs(a)>3*er:
            k=abs(a)/8; cu=(max(b,0)+1.645*er)/8; n=k*k/2/cu; print('   q%-3d turn %.1f deg a pulse, loss at most %.2f in 100 a pulse -> misses at least %.1f a pulse, each at most %.1f deg | at least %.0f misses for each fall of the light'%(q,np.degrees(k),cu*100,n,np.degrees(2*cu/k),n/FALL[c]))
a,b=np.concatenate(ALL[1]),np.concatenate(ALL[2]); g=[np.mean(rng.choice(a,len(a)))-np.mean(rng.choice(b,len(b))) for _ in range(4000)]
print('\nALL FOUR RUNS: first %+.2f, second %+.2f, sound\'s bite %+.2f in 100 a pulse [%+.2f, %+.2f]'%(a.mean(),b.mean(),a.mean()-b.mean(),*np.percentile(g,[2.5,97.5])))
print('IF THE FIELD CAME ONLY WHEN THE LIT QUBIT FALLS: most it could turn anybody, degrees a pulse: '+', '.join('%s %.1f'%(c,np.degrees(p)) for c,p in FALL.items()))
