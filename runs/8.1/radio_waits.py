# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import sys, numpy as np
P = {}
for l in open(sys.argv[1]):
    if l[0] != '#': a, k, t, v = l.split(); P.setdefault(a, {}).setdefault(k.replace('_', ' '), []).append((float(t), float(v)))
P = {a: {k: np.array(v).T for k, v in d.items()} for a, d in P.items()}
J, X9 = P['MAXI_J1820+070_2018'], P['GX_339-4_2011']; bt, br = J['15-50 keV']
S = {'MAXI J1820+070 2018': dict(X={'15-50 keV': J['15-50 keV'], '15-50 keV, 3-day mean': np.array([bt, [br[np.abs(bt - a) <= 1.5].mean() for a in bt]])}, R=J['radio'], wx=(58365, 58382, 58408.5), wr=(58365, 58386, 58420), win=(58376, 58440)),
     'GX 339-4 2011': dict(X={'hot gas': X9['hot gas'], '4-9 keV': X9['4-9 keV']}, R=X9['radio'], wx=(55587, 55590, 55625), wr=(55580, 55598, 55650), win=(55584, 55650))}
def marks(t,v,w):
    lo,a,b=w; k=(t>=a)&(t<=b); i=np.where(k)[0]; sm=np.convolve(np.pad(v,1,'edge'),np.ones(3)/3,'valid'); p=i[sm[i].argmax()]; hi=sm[p]; low=np.sort(v[(t>=lo)&(t<=t[p])])[:3].mean(); o={'top':t[p],'low':low/hi}
    for q in (.25,.5):
        s=low+q*(hi-low); u=np.where((t<t[p])&(t>=lo)&(v<s))[0]; o[q]=(t[u[-1]],t[u[-1]+1]) if len(u) else (np.nan,np.nan)
        d=np.where((t>t[p])&(v<s))[0]; o[-q]=(t[d[0]-1],t[d[0]]) if len(d) else (np.nan,np.nan)
    return o
def cc(t,f,T,X,L):
    r=np.full(len(L),-1.)
    for i,l in enumerate(L):
        a=(t-l>=T[0])&(t-l<=T[-1]); b=(T+l>=t[0])&(T+l<=t[-1]); q=[]
        if a.sum()>=max(6,.35*len(t)): q.append(np.corrcoef(f[a],np.interp(t[a]-l,T,X))[0,1])
        if b.sum()>=max(6,.35*len(T)): q.append(np.corrcoef(X[b],np.interp(T[b]+l,t,f))[0,1])
        if q: r[i]=np.mean(q)
    i=np.nanargmax(r); a=b=i
    while a>0 and r[a-1]>.8*r[i]: a-=1
    while b<len(L)-1 and r[b+1]>.8*r[i]: b+=1
    return np.sum(L[a:b+1]*r[a:b+1])/np.sum(r[a:b+1]),L[i],r[i],a==0 or b==len(L)-1
def rng(a,b): return '%.1f to %.1f'%(a[0]-b[1],a[1]-b[0])
rg=np.random.default_rng(6)
for nm,s in S.items():
    r=s['R']; r=r[:,(r[0]>s['wr'][0]-15)&(r[0]<s['wr'][2]+30)]
    if True:
        m=marks(r[0],r[1],s['wr']); print('\n%s radio: quarter up %.1f-%.1f, half up %.1f-%.1f, top %.1f, half down %.1f-%.1f, low is %.2f of top'%(nm,*m[.25],*m[.5],m['top'],*m[-.5],m['low'])); print('   radio',' '.join('%.1f:%.3g'%tuple(z) for z in r.T if s['wr'][0]<z[0]<s['wr'][2]))
        for q,x in s['X'].items():
            z=marks(x[0],x[1],s['wx']); print('  X %s: quarter up %.1f-%.1f, half up %.1f-%.1f, top %.1f, half down %.1f-%.1f, low is %.2f of top\n     RADIO LATE BY: quarter %s | half up %s | top %.1f | half down %s'%(q,*z[.25],*z[.5],z['top'],*z[-.5],z['low'],rng(m[.25],z[.25]),rng(m[.5],z[.5]),m['top']-z['top'],rng(m[-.5],z[-.5])))
        x=list(s['X'].values())[0]; print('   X',' '.join('%.1f:%.3g'%tuple(z) for z in x.T if s['wx'][0]<z[0]<s['wx'][2]))
    if True:
        a,b=s['win']; r=r[:,(r[0]>=a)&(r[0]<=b)]; top=marks(r[0],r[1],s['wr'])['top']; L=np.arange(-15,30.1,.5); rg=np.random.default_rng(6)
        for q,x in s['X'].items():
            x=x[:,(x[0]>=a-25)&(x[0]<=b)]; z=marks(x[0],x[1],s['wx']); xt,xv=z['top'],np.interp(z['top'],x[0],x[1]); lo=z['low']*xv; low=x[0][(x[0]>=s['wx'][0])&(x[0]<=xt)][np.argmin(x[1][(x[0]>=s['wx'][0])&(x[0]<=xt)])]; xr=lambda u:np.where(np.asarray(u)<low,0,np.clip(np.interp(u,x[0],x[1])/xv,0,None))
            up=lambda u:np.array([max([xr(np.array([v]))[0]]+[xr(np.array([p]))[0] for p in x[0] if s['wx'][0]<=p<=min(v,xt)]) if v>s['wx'][0] else 0 for v in u]).clip(0,1); hi=r[1].max(); W=(x[0]>=s['wx'][0]); X=x[:,W]
            c=cc(r[0],r[1],X[0],X[1],L); print('\n%s against %s, curve matching: REAL middle %.1f peak %.1f r %.2f'%(nm,q,*c[:3]))
            for lab,fn in (('whole return',lambda w:hi*np.where(r[0]-w<s['wx'][0],0,xr(r[0]-w))),('real fall kept',lambda w:np.where(r[0]<=top,hi*up(r[0]-w),r[1]))):
                o=[]
                for w in (0,3,6,10):
                    v=[cc(r[0],np.clip(fn(w)+rg.normal(0,.04*hi,r.shape[1]),0,None),X[0],X[1],L) for _ in range(100)]; o.append('%d: %.1f [%.1f, %.1f]'%(w,*np.percentile([e[0] for e in v],[50,2.5,97.5])))
                print('   planted %-15s '%lab+' | '.join(o))
