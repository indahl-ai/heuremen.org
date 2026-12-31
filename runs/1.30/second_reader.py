# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,math
import numpy as np
A=os.path.expanduser('~/repo/arxiv_one_readout/')
def bits(a,n): return np.unpackbits(a.astype(np.uint8),axis=1)[:,::-1][:,:n]
def wrap(x): return (x+180)%360-180
P=json.load(open(A+'control_run/backend_properties_ibm_kingston.json'))
NB={q:set() for q in range(156)}
for g in P['gates']:
    if len(g.get('qubits',[]))==2: a,b=g['qubits']; NB[a].add(b); NB[b].add(a)
XY={20*r+i:(i,2*r) for r in range(8) for i in range(16)}
for q in range(156):
    if q not in XY: XY[q]=(XY[min(NB[q])][0],2*(q//20)+1)
def sites(a,b): return math.dist(XY[a],XY[b])
def links(lit):
    d={q:0 for q in lit}; f=list(lit)
    for a in f:
        for b in NB[a]:
            if b not in d: d[b]=d[a]+1; f.append(b)
    return d
def load(folder,name):
    d=A+folder+'/'; return json.load(open(d+'job_%s.json'%name)),np.load(d+'raw_%s.npz'%name)
def read(z,meta,n,want):
    ""
    s={}
    for i,m in enumerate(meta):
        k=want(m)
        if k: b=bits(z['fin_%d'%i],n); o=s.setdefault(k,[0,0]); o[0]=o[0]+b.sum(0); o[1]+=len(b)
    return {k:(1-2*v[0]/v[1],v[1]) for k,v in s.items()}
def turn(r,N,M='M',D='D'):
    ""
    p=[]
    for m in (M,D): (x,n),(y,_)=r[m,N,'X'],r[m,N,'Y']; p.append((x+1j*y,n))
    e=np.degrees(np.sqrt(sum(1/(n*np.maximum(abs(v),1e-9)**2) for v,n in p))); return np.degrees(np.angle(p[0][0]*np.conj(p[1][0]))),e
def control(chip,K,folder='control_run'):
    ""
    j,z=load(folder,'ibm_'+chip); lit={1:j['K1'],10:j['K10'],39:j['E']}[K]; arm='S' if K==39 else 'C'
    return j['S'],lit,read(z,j['meta'],len(j['S']),lambda m:(m['mode'],m['N'],m['setting'][0]) if m['arm']==arm and m['K']==K else None)
