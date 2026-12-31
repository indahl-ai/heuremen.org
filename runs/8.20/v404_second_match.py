# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np,json
from PIL import Image,ImageDraw
from scipy import ndimage as nd,stats
S=__import__('os').path.expanduser('~/work/night_20261230/shipping/v404_second/')

a=np.asarray(Image.open(S+'rad.png').convert('RGB')).astype(int); R,G,B=a[...,0],a[...,1],a[...,2]
gc=[x for x in range(62,564) if (abs(a[14:320,x]-217).max(1)<14).mean()>.35]; print('grid lines at',gc)
g=[np.mean(q) for q in np.split(gc,np.where(np.diff(gc)>2)[0]+1)]; px=(g[-1]-g[0])/(2*(len(g)-1)); X0=g[0]-2*px; T=lambda x:188+(x-X0)/px; print('px a day %.2f, day 0 at %.1f'%(px,X0))
org=(R>170)&(R-B>90)&(G<190); blu=(B-R>50)&(B>140)
top=np.zeros_like(org); top[13:324]=1; top[13:62,60:190]=0
def curve(m,y0,v0,pd):
    o=[]
    for x in range(61,565):
        y=np.where(m[:,x])[0]
        if len(y): o.append((T(x),np.log10(np.mean(10**(v0-(y-y0)/pd)))))
    return np.array(o)
r5=curve(org&top,34,.5,116.5); r17=curve(blu&top,34,.5,116.5); pn=np.zeros_like(org); pn[530:626]=1; pn[530:566,60:135]=0; pn[612:626]=0; isg=curve(org&pn,539,4,23.0); print('columns read: 5.1 GHz',len(r5),'17.6 GHz',len(r17),'INTEGRAL 25 to 200 keV',len(isg))

q=np.load(S+'x3.npz'); D=json.load(open(S+'dots.json')); t=q['t']; hi=q['hi'].copy(); hi[hi>4.7]=np.nan; hi[(np.arange(len(hi))<86)&(hi>1)]=np.nan; hi[(np.arange(len(hi))>856)&(hi>1)]=np.nan;
for d0 in D:
    c=int(round(d0['px']));
    for k in range(c-4,c+5):
        l=[hi[u] for u in range(k-6,k) if np.isfinite(hi[u]) and hi[u]>.3][-1:]; r=[hi[u] for u in range(k+1,k+7) if np.isfinite(hi[u]) and hi[u]>.3][:1]
        if np.isfinite(hi[k]) and abs(hi[k])<.03 and l and r and min(l[0],r[0])>1: hi[k]=np.nan
ok=~np.isnan(hi); hi=np.interp(t,t[ok],hi[ok]); hi=nd.grey_erosion(hi,size=3); gap=q['gap']
E=np.array([d['v'] for d in D]); e=np.array([(d['up']+d['dn'])/2 for d in D]); tt=np.array([d['t'] for d in D]); hw=np.array([d['half_h'] for d in D])/24
def xr(h=None,f=np.mean,lag=0):
    o=[]
    for c,w in zip(tt,hw):
        w=w if h is None else h/24; m=(abs(t+lag-c)<=w)&~gap; o.append(f(hi[m]) if m.sum()>2 else np.nan)
    return np.array(o)
def rd(c,h,mn=3):
    o=[]
    for s in tt: m=abs(c[:,0]-s)<=h/24; o.append(np.mean(c[m,1]) if m.sum()>=mn else np.nan)
    return np.array(o)
X=xr(); X=np.maximum(X,0.02); XI=rd(isg,3)

def part(x,y,z):
    r=stats.rankdata; x,y,z=r(x),r(y),r(z); f=lambda u:u-np.polyval(np.polyfit(z,u,1),z); return np.corrcoef(f(x),f(y))[0,1]
def pairs(ex,on,held,tol):
    w=n=0
    for i in range(len(ex)):
        for j in range(i):
            if abs(held[i]-held[j])<=tol and on[i]!=on[j]: n+=1; w+=(ex[i]>ex[j])==(on[i]>on[j])
    return w,n
rng=np.random.default_rng(820)
def boot(f,n,k=4000):
    v=[]
    for _ in range(k):
        i=rng.integers(0,n,n)
        if len(set(i))>4:
            z=f(i)
            if np.isfinite(z): v.append(z)
    return np.percentile(v,[2.5,97.5])
print('\nX-rays alone, all %d dots: rank match %.2f, plain match %.2f'%(len(E),stats.spearmanr(E,X)[0],np.corrcoef(E,X)[0,1]))
rows={}
for nm,c in (('5.1 GHz',r5),('17.6 GHz',r17)):
    for h in (3,4.5,6,9):
        P=rd(c,h); m=~np.isnan(P)&~np.isnan(X); ex,p,x=E[m],P[m],np.log10(X[m]); n=m.sum()
        a1=part(ex,p,x); a2=part(ex,x,p); b1=boot(lambda i:part(ex[i],p[i],x[i]),n); b2=boot(lambda i:part(ex[i],x[i],p[i]),n); w1=pairs(ex,p,x,.3); w2=pairs(ex,x,p,.2)
        print('%s within %.1f h: %2d dots | plain ranks: radio %.2f, X-rays %.2f | radio, X-rays held %.2f (%.2f to %.2f) | X-rays, radio held %.2f (%.2f to %.2f) | alike pairs: more radio more extra %d of %d, more X-rays more extra %d of %d'%(nm,h,n,stats.spearmanr(ex,p)[0],stats.spearmanr(ex,x)[0],a1,*b1,a2,*b2,*w1,*w2)); rows[nm,h]=(m,P)
print('\nThe dots by name, brightest first. X-rays 100 to 200 keV: average, and highest hour, within the dot\'s own 6 hours')
P5,P17=rd(r5,4.5),rd(r17,4.5); xm=xr(f=np.max)
for i in np.argsort(-E): print('%.2f  extra %5.2f +- %.2f  X-rays %5.2f, top %.2f (%3.0f%% of the highest dot)  5.1 GHz %s  17.6 GHz %s  INTEGRAL 25 to 200 keV %s'%(57000+tt[i],E[i],e[i],X[i],xm[i],100*X[i]/X.max(),*(('%5.2f Jy'%10**v if np.isfinite(v) else '   none') for v in (P5[i],P17[i])),('%5.0f'%10**XI[i] if np.isfinite(XI[i]) else ' none')))
np.savez(S+'t8.npz',E=E,e=e,tt=tt,X=X,xm=xm,XI=XI,P5=P5,P17=P17)
print('\n==== harder tests')
print('my two X-ray rulers against each other, ranks: %.2f over %d dots'%(stats.spearmanr(X,XI,nan_policy='omit')[0],np.isfinite(XI).sum()))
orb=np.digitize(tt,[193.3,196.2,198.7,201.2]); nmO=['1554','1555','1556','1557','1558']; day=np.floor(tt).astype(int)
def blockrange(f,m,k=4000):
    ds=np.unique(day[m]); ix=np.where(m)[0]; v=[]
    for _ in range(k):
        i=np.concatenate([ix[day[ix]==d] for d in rng.choice(ds,len(ds))])
        if len(set(i))>4:
            with np.errstate(all='ignore'): z=f(i)
            if np.isfinite(z): v.append(z)
    return np.percentile(v,[2.5,97.5])
for lab,XX in (('average X-rays',X),('highest hour of X-rays',xm),('INTEGRAL 25 to 200 keV',XI)):
    for nm,c in (('5.1 GHz',r5),('17.6 GHz',r17)):
        P=rd(c,6); m=np.isfinite(P)&np.isfinite(XX); f=lambda i:part(E[i],P[i],XX[i]); h=lambda i:part(E[i],XX[i],P[i]); i=np.where(m)[0]
        print('%s, %s within 6 h, %d dots: radio %.2f, whole days redrawn (%.2f to %.2f); X-rays %.2f (%.2f to %.2f)'%(lab,nm,len(i),f(i),*blockrange(f,m),h(i),*blockrange(h,m)))
print('\nby orbit, extra against X-rays, ranks:');
for k in range(5):
    m=orb==k; P=rd(r5,6); mm=m&np.isfinite(P); P2=rd(r17,6); m2=m&np.isfinite(P2)
    sp=lambda u,v:stats.spearmanr(u,v)[0] if len(u)>3 else np.nan
    print('  orbit %s: %d dots, X-rays %.2f | 5.1 GHz %.2f on %d | 17.6 GHz %.2f on %d'%(nmO[k],m.sum(),sp(E[m],X[m]),sp(E[mm],P[mm]),mm.sum(),sp(E[m2],P2[m2]),m2.sum()))
print('\nextra = a x X-rays + b x radio + c, weighted by each dot\'s own error, 6 h')
for nm,c in (('5.1 GHz',r5),('17.6 GHz',r17)):
    P=10**rd(c,6); m=np.isfinite(P); A=np.c_[X[m],P[m],np.ones(m.sum())]/e[m,None]; y=E[m]/e[m]; w=np.linalg.lstsq(A,y,rcond=None)[0]; chi=((A@w-y)**2).sum(); dof=m.sum()-3; cov=np.linalg.inv(A.T@A)*max(1,chi/dof)
    only=lambda cs:((A[:,cs]@np.linalg.lstsq(A[:,cs],y,rcond=None)[0]-y)**2).sum(); print('  %s %d dots: X-rays %.2f +- %.2f, radio %.2f +- %.2f per Jy; misfit %.1f with both, %.1f X-rays only, %.1f radio only, %.1f neither'%(nm,m.sum(),w[0],cov[0,0]**.5,w[1],cov[1,1]**.5,chi,only([0,2]),only([1,2]),only([2])))
low=X<.2; print('\ndots with X-rays under 0.2 (the quietest):',', '.join('%.2f extra %.1f +- %.1f'%(57000+tt[i],E[i],e[i]) for i in np.argsort(-E) if low[i])); w=1/e[low]**2; mm=low&(orb<4); w2=1/e[mm]**2
print('  their average, weighted: all %.2f +- %.2f; without the quiet last orbit %.2f +- %.2f'%((E[low]*w).sum()/w.sum(),w.sum()**-.5,(E[mm]*w2).sum()/w2.sum(),w2.sum()**-.5))
