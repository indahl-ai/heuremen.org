# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,collections,numpy as np
A=os.path.expanduser('~/repo/arxiv_one_readout/'); X1=os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-21-readout-vs-idle/')
wrap=lambda x:(x+180)%360-180
def arms(J,Z,n,key):
    ""
    s={}
    for i,m in enumerate(J['meta']):
        k=key(m)
        if k: b=np.unpackbits(Z['fin_%d'%i].astype(np.uint8),axis=1)[:,::-1][:,:n]; o=s.setdefault(k,[0,0]); o[0]=o[0]+b.sum(0); o[1]+=len(b)
    return {(a,N):((1-2*s[a,N,'X'][0]/s[a,N,'X'][1])+1j*(1-2*s[a,N,'Y'][0]/s[a,N,'Y'][1]),s[a,N,'X'][1]) for a,N,h in s if h=='X'}
def angle(H,N,lit='M',dark='D'):
    (p,n),(d,_)=H[lit,N],H[dark,N]; return np.degrees(np.angle(p*np.conj(d))),np.degrees(np.hypot(1/np.maximum(abs(p),1e-9),1/np.maximum(abs(d),1e-9))/np.sqrt(n))
def fit(D,lim=90,extra=2.,step=.01):
    ""
    G=np.arange(-round(lim/step),round(lim/step))*step; c=sum(wrap(a[:,None]-N*G[None])**2/(e[:,None]**2+extra**2) for N,(a,e) in D.items())
    return G[c.argmin(1)],c.min(1),1/np.sqrt(sum(N*N/(e**2+extra**2) for N,(a,e) in D.items())),c[:,abs(G)<=22.5].min(1)
def med(v,f=np.median,s=(1,2),n=4000):
    b=[np.sort(np.percentile(f(v[np.random.default_rng(x).integers(0,len(v),(n,len(v)))],1),[2.5,97.5])) for x in s]; return '%.2f (%.2f to %.2f; second seed %.2f to %.2f)'%(f(v),*b[0],*b[1])
def control(c,d='control_run'):
    J=json.load(open(A+d+'/job_ibm_%s.json'%c)); return J['S'],arms(J,np.load(A+d+'/raw_ibm_%s.npz'%c),len(J['S']),lambda m:(m['mode'],m['N'],m['setting'][0]) if m['arm']=='S' and m['K']==39 else None)
def first(c):

    J=json.load(open(X1+'job_ibm_%s.json'%c)); H=arms(J,np.load(X1+'raw_ibm_%s.npz'%c),len(J['S']),lambda m:({'M0':'M','D':'D'}[m['mode']],m['N'],m['quad']) if m['mode'] in('M0','D') else None); return J['S'],{k:(np.conj(v),n) for k,(v,n) in H.items()}
