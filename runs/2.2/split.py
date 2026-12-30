# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,re,os,collections,multiprocessing as mp,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
import attack as T; E=T.E; L=E.L
F={'stretched':(lambda t,p:-(t/p[0])**p[1],[60,1.1],([5,.4],[3000,3])),'exp+gauss':(lambda t,p:-t/p[0]-(t/p[1])**2,[80,90],([5,8],[5000,5000]))}
def curve(r,ts,ly,se):
    if r=='interp': return lambda t:np.interp(t,np.r_[0,ts],np.r_[0,ly])
    f,p0,b=F[r]; q=least_squares(lambda p:(f(ts,p)-ly)/np.hypot(se,.01),p0,bounds=b,x_scale=[50,1 if r=='stretched' else 50]).x; return lambda t:f(t,q)
def sp(cv,t,lk,se,slope=True):
    w=1/np.hypot(se,.01)
    if slope: return least_squares(lambda q:(cv(q[0]+q[1]*t)-lk)*w,[0,1],bounds=([-15,.3],[25,2]),x_scale=[1,.1]).x
    return least_squares(lambda q:(cv(q[0]*t)-lk)*w,[1],bounds=([.3],[2])).x
def one(a):
    chip,run=a; o=E.true_looks.ours(chip,run); cp=set(E.true_looks.copies(chip,run)); e=[x for x in E.CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']][0]; z=np.load(f'{E.P}ibm_{chip}/run{run}_results.npz'); A={}
    for k in z.files:
        b,reg=k.split('__'); i=int(reg[1:])
        if b[0] in 'FTK' and (b not in A or i>A[b][0]): A[b]=(i,k)
    F0,F1=z[A['F0'][1]],z[A['F1'][1]]; c0=F0.mean(0); d=F1.mean(0)-c0; sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2); pr=lambda b:2*np.real((z[A[b][1]]-c0)*np.conj(d))/abs(d)**2-1
    x,y=pr('T0|X'),pr('T0|Y'); W=[w for w in sorted(int(k) for k in e['clock_to_witness']) if np.hypot(x.mean(0)[w],y.mean(0)[w])>.15 and sep[w]>3 and w not in e['looked_at']]; g=np.random.default_rng(int(run))
    def val(b):
        x,y=pr(b+'|X')[:,W],pr(b+'|Y')[:,W]; nz=x.var(0).mean()/len(x)+y.var(0).mean()/len(y); S=lambda u,v,k:np.mean(u.mean(0)**2+v.mean(0)**2)-k*nz; s=S(x,y,1); bs=[S(x[g.integers(0,len(x),len(x))],y[g.integers(0,len(y),len(y))],2) for _ in range(20)]; return s,np.std(bs)
    s0,e0=val('T0'); pt={}
    for b in sorted({k.split('|')[0] for k in A if re.match(r'[TK]\d+\|X',k)}):
        n=int(b[1:]);
        if b=='T0' or (b[0]=='K' and (n in cp or n not in o)): continue
        s,es=val(b); n=o[n] if b[0]=='K' else n
        if s>4*es: pt[b[0],n]=(.5*np.log(s/s0),.5*np.hypot(es/s,e0/s0))
    ts=np.array(sorted(n for k,n in pt if k=='T' and n<=120),float); ns=np.array(sorted(n for k,n in pt if k=='K' and 8<=n*L[chip]<=62),float)
    if len(ts)<4 or ts.max()<60 or len(ns)<3: return None
    ly,se=np.array([pt['T',int(t)] for t in ts]).T; lk,sk=np.array([pt['K',int(n)] for n in ns]).T; t=ns*L[chip]; R=dict(chip=chip,run=run,real={},one={},trap={},plant={})
    for r in ('stretched','exp+gauss','interp'):
        cv=curve(r,ts,ly,se); R['real'][r]=sp(cv,t,lk,sk).tolist(); R['one'][r]=float(sp(cv,t,lk,sk,False)[0]); m=np.isin(ts,(20,30));
        if m.sum()==2 and (~m).sum()>=3: R['trap'][r]=float(sp(curve(r,ts[~m],ly[~m],se[~m]),ts[m],ly[m],se[m],False)[0])
    for (S,P) in ((0,1),(0,.9),(4,1),(4,.9)):
        for tr in ('stretched','exp+gauss'):
            c=curve(tr,ts,ly,se); y2=c(ts)+g.normal(0,se); k2=c(S+P*t)+g.normal(0,sk)
            for r in ('stretched','exp+gauss','interp'): R['plant'][f'{S},{P}|{tr}|{r}']=sp(curve(r,ts,y2,se),t,k2,sk).tolist()
    return R
if __name__=='__main__':
    todo=[(r['chip'],r['run']) for r in json.load(open('turn_equation_rows.json'))]
    with mp.Pool(6) as p: R=[r for r in p.map(one,todo,chunksize=3) if r]
    json.dump(R,open('split_rows.json','w'))
    def ci(x):
        o=[]
        for s in (1,2): g=np.random.default_rng(s); o.append(np.percentile([np.median(g.choice(x,len(x))) for _ in range(2000)],[2.5,97.5]))
        return f'{np.median(x):.2f} [{o[0][0]:.2f}, {o[0][1]:.2f}]'+('' if np.abs(o[0]-o[1]).max()<.015 else f' s2 [{o[1][0]:.2f}, {o[1][1]:.2f}]')
    six=[r for r in R if r['chip']!='phoenix']; print(f'runs {len(R)} of {len(todo)}\nPLANTED, six chips, worst case over rulers (truth read by another ruler):')
    for sP in ('0,1','0,0.9','4,1','4,0.9'):
        v=[(k,np.median([r['plant'][k][0] for r in six]),np.median([r['plant'][k][1] for r in six])) for k in R[0]['plant'] if k.split('|')[0]==sP]; print(f'  truth fee,rate {sP}: fee read {min(x[1] for x in v):+.1f} to {max(x[1] for x in v):+.1f} us, rate read {min(x[2] for x in v):.2f} to {max(x[2] for x in v):.2f}')
    for c in L:
        v=[r for r in R if r['chip']==c]
        if not v: print(c,'none'); continue
        print(f'{c} runs {len(v)}')
        for r in ('stretched','exp+gauss','interp'): tp=[x['trap'][r] for x in v if r in x['trap']]; print(f"   {r:10s} fee {ci([x['real'][r][0] for x in v])} us | rate {ci([x['real'][r][1] for x in v])} | one number, no fee {ci([x['one'][r] for x in v])} | TRAP waits {ci(tp) if tp else '-'}")
