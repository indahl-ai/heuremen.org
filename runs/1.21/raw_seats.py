# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import os,sys,json,collections
import numpy as np
sys.path.insert(0,os.path.expanduser('~/work/seat/ladder')); from shut_seats import is_open
HELD={'marrakesh':{111,113,115,119}}; B=os.path.expanduser('~/repo/arxiv_one_readout/'); bits=lambda a,k:((a[:,a.shape[1]-1-k//8]>>(k%8))&1); T=collections.defaultdict(dict); TOT={}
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
    A={}
    for md in 'DM':
        v=[];n=0
        for st in 'XY':
            a=np.concatenate([z['fin_%d'%i] for i,m in enumerate(J['meta']) if m['arm']=='C' and m['mode']==md and m['N']==8 and m['K']==10 and m['setting'][0]==st]); n=len(a); v.append(np.array([1-2*bits(a,k).mean() for k in range(len(S))]))
        A[md]=v[0]+1j*v[1]
    run=c+(' next day' if d=='dose_repeat' else ''); print('\n#### %s, %d shots a setting'%(run,n)); D=[dist(e) for e in J['K10']]
    for st in (1,2,3):
        L=[]
        for k,q in enumerate(S):
            w=[(x.get(q,99),e) for x,e in zip(D,J['K10']) if x.get(q,99)<=4]
            if len(w)!=1 or w[0][0]!=st or not is_open('ibm_'+c,q) or q in HELD.get(c,set()): continue
            a,b=A['D'][k],A['M'][k]; t=np.degrees(np.angle(b/a)); e=np.degrees(np.sqrt((1/abs(a)**2+1/abs(b)**2)/n)); L.append((w[0][1],q,abs(a),abs(b),t,e)); T[(w[0][1],q,st)][run]=(t,e,abs(a),abs(b))
        s=[x for x in L if abs(x[4])>3*x[5]]; TOT[run,st]=(len(s),len(L)); print(' seat %d: turned past 3 errors %d of %d'%(st,len(s),len(L)))
        for x in L: print('   light q%-3d q%-3d arrow %.2f -> %.2f  turn %+7.1f (%.1f)%s'%(*x,'  <<' if abs(x[4])>3*x[5] else ''))
print('\nTURNED PAST 3 ERRORS: '+' | '.join('%s: first %d of %d, second %d of %d, third %d of %d'%(r,*TOT[r,1],*TOT[r,2],*TOT[r,3]) for r in ('fez','fez next day','kingston','marrakesh')))
print('\nSAME LIGHT: BIGGEST FIRST SEAT BESIDE BIGGEST SECOND SEAT, sizes')
for r in ('fez','fez next day','kingston','marrakesh'):
    o=[]
    for l in sorted({k[0] for k in T}):
        f=[(abs(v[r][0]),k[1],v[r][0]) for k,v in T.items() if k[0]==l and k[2]==1 and r in v]; s=[(abs(v[r][0]),k[1],v[r][0]) for k,v in T.items() if k[0]==l and k[2]==2 and r in v]
        if f and s: o.append((max(s)[0]>max(f)[0],'q%d: q%d %+.0f, q%d %+.0f'%(l,max(f)[1],max(f)[2],max(s)[1],max(s)[2])))
    print(' %-13s second bigger at %d of %d lights | '%(r,sum(x[0] for x in o),len(o))+' | '.join(x[1] for x in o))
