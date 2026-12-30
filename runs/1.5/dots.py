# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,sys,numpy as np
from scipy.stats import spearmanr
H='~/repo/arxiv_one_readout/reach_run/'; chip=sys.argv[1]; rec=json.load(open(H+'job_reach_%s.json'%chip)); z=np.load(H+'raw_reach_%s.npz'%chip); pr=json.load(open(H+'props_reach_%s.json'%chip)); g=np.random.default_rng(1)
W=[w['qubits'] for w in pr['gates'] if len(w['qubits'])==2]; P={}
for q in range(156):
    r,c=divmod(q,20)
    if c<16: P[q]=(c,2*r)
for a,b in W:
    for u,v in ((a,b),(b,a)):
        if u%20>=16: P[u]=(P[v][0],2*(u//20)+1)
XY=np.array([P[q] for q in range(156)],float); L=rec['info']['layouts']; ks=list(z.files)
def key(i): return [k for k in ks if k.endswith('_%d'%i) and 'fin' in k][0]
def ev(l,m,s,n):
    a=[]
    for i,x in enumerate(rec['meta']):
        if x['layout']==l and x['mode']==m and x['setting']==s and x['N']==8: a.append(z[key(i)])
    a=np.concatenate(a); return 1-2*np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:n].mean(0)
U=[]
for l,q in enumerate(L):
    n=len(q['S']); D=[ev(l,'D',s,n) for s in ('XX','YY')]; M=[ev(l,'M',s,n) for s in ('XX','YY')]; d=np.degrees((np.arctan2(M[1],M[0])-np.arctan2(D[1],D[0])+np.pi)%(2*np.pi)-np.pi)/8; rd=np.hypot(*D); rm=np.hypot(*M); e=np.degrees(np.sqrt(1/rd**2+1/rm**2)/np.sqrt(8000))/8
    R=np.linalg.norm(XY[q['S']][:,None]-XY[q['E']][None],axis=2)
    for j,s in enumerate(q['S']): U.append((l,s,d[j],e[j],R[j],min(rd[j],rm[j])))
lay=np.array([u[0] for u in U]); nm=np.array([u[1] for u in U]); y=np.array([u[2] for u in U]); er=np.array([u[3] for u in U]); R=np.array([u[4] for u in U]); arrow=np.array([u[5] for u in U]); ok=arrow>.056; near=R.min(1); print('\n%s: %d readings, faint %d (named: %s)'%(chip,len(y),(~ok).sum(),['q%d'%q for q in nm[~ok]]))
for r in np.unique(np.round(near,2)):
    k=ok&(np.round(near,2)==r)
    if r<5.1 and k.sum()>2: print('  %.2f steps: %3d readings, middle turn %+.2f, half of them %+.2f to %+.2f, past 3 errors %d down %d up'%(r,k.sum(),np.median(y[k]),*np.quantile(y[k],[.25,.75]),(y[k]<-3*er[k]).sum(),(y[k]>3*er[k]).sum()))
ps=np.arange(.5,8.01,.5)
def fitA(x,t):
    b=t/x; o=np.argsort(b); w=np.abs(x)[o].cumsum(); return b[o][np.searchsorted(w,w[-1]/2)]
F={'every lit dot adds':lambda p:(R**-p).sum(1),'nearest lit only':lambda p:near**-p,'adds, then squared':lambda p:(R**-(p/2)).sum(1)**2}
def score(y):
    out={}
    for n,f in F.items():
        T=[];B=[]
        for l in range(3):
            tr=ok&(lay!=l); te=ok&(lay==l); c=[]
            for p in ps: x=f(p); A=fitA(x[tr],y[tr]); c.append((np.abs(y[tr]-A*x[tr]).mean(),p,A))
            _,p,A=min(c); T.append(1-np.abs(y[te]-A*f(p)[te]).mean()/np.abs(y[te]).mean()); B.append(p)
        out[n]=(np.mean(T),T,B)
    return out
for n,(m,T,B) in score(y).items(): print('  %-22s explains %.2f of the size on the ball it never saw (%s), falls as r to the power %s'%(n,m,' '.join('%.2f'%t for t in T),B))
q=np.zeros(200)
for i in range(200):
    v=y.copy()
    for l in range(3): k=np.where(ok&(lay==l))[0]; v[k]=v[g.permutation(k)]
    q[i]=max(a[0] for a in (score(v).values() if i<60 else [(np.nan,)]))
print('  turns dealt to other names: best of the three explains up to %.2f'%np.nanmax(q))
f=F['every lit dot adds']; c=min((np.abs(y[ok]-fitA(f(p)[ok],y[ok])*f(p)[ok]).mean(),p,fitA(f(p)[ok],y[ok])) for p in ps); fld=c[2]*f(c[1]); left=y-fld; print('  all three balls: power %.1f, one lit dot one step away turns %+.2f degrees a pulse; against the sum, rank %+.2f'%(c[1],c[2],spearmanr(f(c[1])[ok],y[ok])[0]))
o=np.argsort(-np.abs(left)*ok); print('  biggest leftovers, seen/field:',', '.join('q%d(ball %d) %+.1f/%+.1f'%(nm[i],lay[i]+1,y[i],fld[i]) for i in o[:14]))
pr=[(i,j) for i in range(len(y)) for j in range(i) if nm[i]==nm[j] and ok[i] and ok[j] and near[i]<=3 and near[j]<=3]; print('  same name within 3 steps of two different balls: %d pairs, leftover against leftover rank %+.2f, turn against turn %+.2f | %s'%(len(pr),*( [spearmanr([left[i] for i,j in pr],[left[j] for i,j in pr])[0],spearmanr([y[i] for i,j in pr],[y[j] for i,j in pr])[0]] if len(pr)>4 else (np.nan,np.nan)),', '.join('q%d %+.1f %+.1f'%(nm[i],left[i],left[j]) for i,j in sorted(pr,key=lambda t:-abs(left[t[0]])-abs(left[t[1]]))[:8])))
