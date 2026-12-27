"""H-9. THE SEAT NEXT DOOR IS THE QUIET ONE. Each chip is split into patches (2 rows by 4 places). We take the seats with exactly one lit qubit in their own patch and ask how often they turn after 8 pulses,
next door (1 wire) against farther in the same patch. Turned means past 3 errors in the first layout, and past 3 errors and 10 degrees in the second.
python3 next_door.py held   our first count (second layout, 11 seats left out)      python3 next_door.py all   every seat"""
import os,sys,json,collections
import numpy as np
LEFT={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{13,15,84,86,113,115,144}}   # seats our first count left out: they were on hold for other tests
B=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data',''); mode=sys.argv[1]; assert mode in ('held','all'); keep=lambda c,q:mode=='all' or q not in LEFT[c]; bits=lambda a,k:((a[:,a.shape[1]-1-k//8]>>(k%8))&1)
pa=lambda q:(q//20//2,(q%20)//4) if q%20<16 else None; pl=lambda q:(q%20)%4; G=collections.defaultdict(list); X=collections.defaultdict(list)
for d,c in (('control_run','fez'),('dose_repeat','fez'),('control_run','kingston'),('control_run','marrakesh')):
    J=json.load(open(B+d+'/job_ibm_%s.json'%c)); z=np.load(B+d+'/raw_ibm_%s.npz'%c); S=J['S']; adj=collections.defaultdict(set); A={}
    for g in json.load(open(B+'pairs_repeat/pairs_backend_properties_ibm_%s.json'%c))['gates']:
        if len(g['qubits'])==2: a,b=g['qubits']; adj[a].add(b); adj[b].add(a)
    def dist(s,t):
        q={s:0}; f=[s]
        for u in f:
            for v in adj[u]:
                if v not in q: q[v]=q[u]+1; f.append(v)
        return q.get(t,99)
    for md in 'DM':
        v=[]
        for st in 'XY':
            a=np.concatenate([z['fin_%d'%i] for i,m in enumerate(J['meta']) if m['arm']=='C' and m['mode']==md and m['N']==8 and m['K']==10 and m['setting'][0]==st]); n=len(a); v.append(np.array([1-2*bits(a,k).mean() for k in range(len(S))]))
        A[md]=v[0]+1j*v[1]
    for k,q in enumerate(S):
        L=[e for e in J['K10'] if pa(q) and pa(e)==pa(q)]
        if len(L)!=1 or not keep(c,q): continue
        a,b=A['D'][k],A['M'][k]; t=np.degrees(np.angle(b/a)); e=np.degrees(np.sqrt((1/abs(a)**2+1/abs(b)**2)/n)); s=dist(L[0],q); r='same row' if q//20==L[0]//20 else 'other row'
        G[tuple(sorted((pl(q),pl(L[0])))),r].append((c[0]+('2' if d=='dose_repeat' else ''),L[0],q,s,t,abs(t)>3*e)); X[s].append(abs(t)>3*e)
one,far=(sum(X[1]),len(X[1])),(sum(sum(X[s]) for s in X if s>1),sum(len(X[s]) for s in X if s>1)); L1=[(c,q) for c in LEFT for q in LEFT[c]]
print('FIRST LAYOUT, 10 lit: next door %d of %d turn | farther in the patch %d of %d'%(*one,*far)); print('   by wires: '+', '.join('%d: %d of %d'%(s,sum(X[s]),len(X[s])) for s in sorted(X)))
MISS=[]; ADD=[]
TT=collections.defaultdict(dict); BIG=collections.Counter(); ALL=collections.Counter()
for c_ in ('fez','kingston','marrakesh'):
    J=json.load(open(B+'dd_run/job_dd_ibm_%s.json'%c_)); z=np.load(B+'dd_run/raw_dd_ibm_%s.npz'%c_); L=json.load(open(B+'control_run/job_ibm_%s.json'%c_))['E']; S=J['info']['S']; W=np.full((156,156),99); np.fill_diagonal(W,0)
    for x in json.load(open(B+'pairs_repeat/pairs_backend_properties_ibm_%s.json'%c_))['gates']:
        if len(x['qubits'])==2: a,b=x['qubits']; W[a,b]=W[b,a]=1
    for k in range(156): W=np.minimum(W,W[:,k:k+1]+W[k:k+1,:])
    v=[]
    for md in 'DM':
        u=[]
        for st in ('XX','YY'): a=np.concatenate([np.unpackbits(z['fin_%d'%i],axis=1)[:,::-1][:,S] for i,m in enumerate(J['meta']) if (m['mode'],m['N'],m['setting'],m['dd'])==(md,8,st,'off')]); u.append(1-2*a.mean(0))
        v.append(u[0]+1j*u[1])
    t=np.degrees(np.angle(v[1]/v[0])); e=np.degrees(np.sqrt((1/abs(v[0])**2+1/abs(v[1])**2)/len(a)))
    for k,q in enumerate(S):
        l=[x for x in L if pa(x)==pa(q)] if pa(q) else []; MISS.append((c_,int(q))) if len(l)==1 and not keep(c_,q) else None; ADD.append((c_,int(q),int(l[0]),int(W[q,l[0]]),round(float(t[k]),1),round(float(e[k]),1),bool(abs(t[k])>max(10,3*e[k])))) if len(l)==1 and keep(c_,q) and q in LEFT[c_] else None; br=[x for x in L if pa(x) is None and W[x,q]<=2]
        if len(l)==1 and keep(c_,q): h=abs(t[k])>max(10,3*e[k]); key=(tuple(sorted((pl(q),pl(l[0])))),'same row' if q//20==l[0]//20 else 'other row',int(W[q,l[0]])); TT[key][l[0],q,tuple(br)]=TT[key].get((l[0],q,tuple(br)),[])+['%+.0f%s'%(t[k],'*' if h else '')]; BIG[key]+=h; ALL[key]+=1
n1=[k for k in ALL if k[2]==1]; n2=[k for k in ALL if k[2]>1]
print('SECOND LAYOUT, 39 lit: next door %d of %d turn | farther in the patch %d of %d | left out %d: %s'%(sum(BIG[k] for k in n1),sum(ALL[k] for k in n1),sum(BIG[k] for k in n2),sum(ALL[k] for k in n2),len(MISS),MISS or 'nobody'))
for x in ADD: print('   added, %s q%d, light q%d, %d wire(s): turn %+.1f, error %.1f: %s'%(*x[:6],'TURNS' if x[6] else 'quiet'))
