# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,os,io,json,contextlib
import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares
H=os.environ['J1550_DATA'].rstrip('/')+'/'
D={int(k):v for k,v in json.load(open(H+'rx/map.json')).items()}
WI=[(0,.1,17.3,608.1,-2150),(.1,.284,34.6,267.9,-476.1),(.284,.4,78.1,18.8,4.3),(.4,.532,71.4,66.8,-51.4),(.532,.707,95.5,145.8,-61.1),(.707,.867,308.9,-380.6,294.),(.867,1.303,120.6,169.3,-47.7),(1.303,1.84,141.3,146.8,-31.5),(1.84,2.471,202.7,104.7,-17.),(2.471,3.21,342.7,18.7,0),(3.21,4.038,352.2,18.7,0),(4.038,7.111,433.9,-2.4,.75),(7.111,8.331,629.,30.9,0),(8.331,1e9,701.2,25.2,0)]
def ab(E,nh=2.0):
    s=np.zeros_like(E)
    for a,b,c0,c1,c2 in WI: m=(E>=a)&(E<b); s[m]=(c0+c1*E[m]+c2*E[m]**2)/E[m]**3
    return np.exp(-nh*s*1e-2)
def load(n):
    f=H+'rx/xp'+D[n][0].replace('-','')
    if not os.path.exists(f+'_s2.pha.gz'): return None
    s=fits.open(f+'_s2.pha.gz')[1]; b=fits.open(f+'_b2.pha.gz')[1]; r=fits.open(f+'.rsp.gz'); t=s.header['EXPOSURE']; tb=b.header['EXPOSURE']
    e=r[1].data; m=r[2].data; lo=m['ENERG_LO'].astype(float); hi=m['ENERG_HI'].astype(float); R=np.zeros((len(lo),129))
    for i in range(len(lo)):
        q=0; v=np.ravel(m['MATRIX'][i]); fc=np.ravel(m['F_CHAN'][i]); nc=np.ravel(m['N_CHAN'][i])
        for g in range(int(m['N_GRP'][i])): R[i,fc[g]:fc[g]+nc[g]]=v[q:q+nc[g]]; q+=nc[g]
    y=s.data['COUNTS']/t-b.data['COUNTS']/tb; k=(e['E_MIN']>=2.5)&(e['E_MAX']<=20.0)
    er=np.sqrt(s.data['COUNTS']/t**2+b.data['COUNTS']/tb**2+(.01*y)**2); u=(lo>1.5);
    x=lo[u][:,None]+(hi-lo)[u][:,None]*(np.arange(5)+.5)/5
    return dict(n=n,y=y[k],er=er[k],R=R[u][:,k],E=x,dE=(hi-lo)[u],t=t,ab=ab(x.ravel()).reshape(x.shape),area=R.sum(1).max())
G=np.linspace(0,1,161)[1:]
def disk(E,T):
    lx=np.linspace(0,np.log(60),70); r=np.exp(lx); w=np.gradient(lx)*r*r
    z=np.clip(E[...,None]/(T*r**-.75),0,600); return E**2*(w/np.expm1(z)).sum(-1)
def edge(E,Ec,tau): return np.where(E>Ec,np.exp(-tau*(np.maximum(E,Ec)/Ec)**-2.67*(1-np.exp((Ec-np.maximum(E,Ec))/7.))),1.)
S=1.2/2.3548
def line(E,c): return np.exp(-.5*((E-c)/S)**2)/(S*np.sqrt(2*np.pi))
def fold(d,f): return (f*d['ab']).mean(1)*d['dE']@d['R']
def solve(d,T,g,Ec,tau,c,N=None):
    e=edge(d['E'],Ec,tau); A=[fold(d,e*disk(d['E'],T)),fold(d,e*d['E']**-g)]; L=fold(d,line(d['E'],c)); y=d['y'].copy()
    if N is None: A.append(L)
    else: y=y-N*L
    M=np.array(A).T/d['er'][:,None]; sc=np.linalg.norm(M,axis=0); p=np.linalg.lstsq(M/sc,y/d['er'],rcond=None)[0]/sc
    if min(p[0],p[1])<0:
        pass
    pen=1e3*np.minimum(p[:2]*sc[:2],0)/np.linalg.norm(y/d['er']); res=np.r_[(M@p-y/d['er']),pen]; return res,p,L,e
def fit(d,Ec=None,tau=None,c=6.5,N=None,start=None):

    free=['T','g']+(['Ec'] if Ec is None else [])+(['tau'] if tau is None else [])+(['c'] if c is None else [])
    lo=dict(T=.3,g=1.2,Ec=7.1,tau=0.,c=6.4); hi=dict(T=1.6,g=6.,Ec=10.,tau=12.,c=7.5); best=None
    def un(v): q=dict(zip(free,v)); return q['T'],q['g'],q.get('Ec',Ec),q.get('tau',tau),q.get('c',c)
    st=[start] if start is not None else [dict(T=1.05,g=g,Ec=e,tau=t,c=cc) for g,e,t in ((2.5,8.7,1.5),(3.8,8.7,4.),(4.5,8.2,3.)) for cc in ((6.5,7.2) if c is None else (0,))]
    for s in st:
        v=[min(max(s[k],lo[k]+1e-3),hi[k]-1e-3) for k in free]
        r=least_squares(lambda v:solve(d,*un(v),N=N)[0],v,bounds=([lo[k] for k in free],[hi[k] for k in free]),x_scale=[dict(T=.05,g=.2,Ec=.2,tau=.5,c=.2)[k] for k in free],diff_step=1e-4)
        if best is None or 2*r.cost<best['chi']:
            q=un(r.x); res,p,L,e=solve(d,*q,N=N); best=dict(chi=2*r.cost,q=q,p=p,N=(p[2] if N is None else N)*100,free=free,dof=len(d['y'])-len(free)-2-(N is None))
    q=best['q']; cc=q[4]; E=np.array([[cc]]); cont=(edge(E,q[2],q[3])*(best['p'][0]*disk(E,q[0])+best['p'][1]*E**-q[1]))[0,0]; best['ew']=best['N']/100/cont*1000; best['cont']=cont; best['start']=dict(T=q[0],g=q[1],Ec=q[2],tau=q[3],c=q[4]); return best
def limit(d,b,dc,**k):

    ref=b['chi'] if b['N']>0 else fit(d,N=0.,start=b['start'],**k)['chi']; lo=max(b['N'],0)/100; up=lo+.002
    f=lambda x:fit(d,N=x,start=b['start'],**k)['chi']-ref
    while f(up)<dc: lo=up; up=up*1.6
    for _ in range(12):
        m=(lo+up)/2
        if f(m)<dc: lo=m
        else: up=m
    return 100*(lo+up)/2
