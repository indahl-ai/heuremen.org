# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
from PIL import Image
from scipy.stats import spearmanr,rankdata
D='~/work/seat/slow/star/'
a=np.array(Image.open(D+'v404_fig3.jpeg').convert('RGB')).astype(int); H,W=a.shape[:2]; print('picture',W,'by',H)
g=a.sum(2)/3; sat=a.max(2)-a.min(2); black=(g<110)&(sat<40)

rr=np.where(black.mean(1)>.6)[0]; cc=np.where(black.mean(0)>.6)[0]; top,bot=rr.min(),rr.max(); L,Rr=cc.min(),cc.max(); print('frame rows',top,bot,'columns',L,Rr)

bt=[x for x in range(L+3,Rr-2) if black[bot-9:bot-2,x].mean()>.8]; lt=[y for y in range(top+3,bot-2) if black[y,L+3:L+8].mean()>.8]
def groups(v):
    o=[]
    for k in v:
        if o and k-o[-1][-1]<=1: o[-1].append(k)
        else: o.append([k])
    return [np.mean(k) for k in o]
bt,lt=groups(bt),groups(lt); print('bottom ticks',np.round(bt,1)); print('left ticks',np.round(lt,1))
kx=np.polyfit(bt,np.arange(4,4+2*len(bt),2),1)
z=min(lt,key=lambda y:abs(y-(bot-(lt[-1]-lt[0])/(len(lt)-1)*5))); u=(lt[-1]-lt[0])/(len(lt)-1)*10; V=lambda y:(z-y)/u
print('pixels a day %.2f, pixels a unit %.1f, zero at row %.1f'%(1/kx[0],u,z))
shade=lambda x:np.median(g[int(bot-40):int(bot-10),x])<240
assert not black[[int(round(q)) for q in lt],L+17].any(),'an axis tick mark reaches into the curve'
C=[]
for x in range(L+17,Rr-16):
    t=np.polyval(kx,x); y0=int(z-4.62*u) if 11<t<11.17 else int(z-4.2*u)
    r=np.where(black[y0:bot-12,x])[0]+y0
    if shade(x) or len(r)==0: continue
    k=np.where((r<z-3)|(r>z+3))[0]; r=r[k] if len(k) else r
    C.append((t,V(r.min()),V((r.min()+r.max())/2),V(r.max())))
C=np.array(C); print('columns read',len(C),'highest %.2f at day %.2f'%(C[C[:,1].argmax(),1],C[C[:,1].argmax(),0]))
T=np.load(D.replace('star/','rr_v4/')+'T.npy'); G=np.array([[float(v) for v in l.split()] for l in open(D+'v404_out.txt').read().split('every gamma dot')[1].split('\n')[1:] if l.strip()])
def X(t,h,j): k=abs(C[:,0]-t)<=h; return C[k,j].mean() if k.sum()>=3 else np.nan
A=np.array([[X(t,.125,j) for j in (1,2,3)] for t in G[:,0]])
print('\nday   extra  error | X-ray in the same 6 h: upper edge, middle, lower edge of the drawn line | radio 17.6 GHz, 5 GHz (Jy)')
R={round(t[0],2):t[3:5] for t in T}
B=np.array([R.get(round(t,2),(np.nan,np.nan)) for t in G[:,0]])
for g1,x1,b1 in zip(G,A,B): print('%6.2f %6.2f %5.2f | %5.2f %5.2f %5.2f | %6.3f %6.3f'%(*g1,*x1,*b1))
def part(x,y,w):
    x,y,w=[rankdata(v) for v in (x,y,w)]; f=lambda v:v-np.polyval(np.polyfit(w,v,1),w); return np.corrcoef(f(x),f(y))[0,1]
def slides(f,x,*o): s=f(x,*o); return s,sum(abs(f(np.roll(x,i),*o))>=abs(s)-1e-9 for i in range(1,len(x))),len(x)-1
sp=lambda x,y:spearmanr(x,y)[0]
rg=np.random.default_rng(1); rg2=np.random.default_rng(2)
def iv(f,*v):
    o=[]
    for r in (rg,rg2):
        q=[f(*[c[i] for c in v]) for i in (r.integers(0,len(v[0]),len(v[0])) for _ in range(2000))]; o.append(np.nanpercentile(q,[2.5,97.5]))
    return '(%.2f to %.2f; second seed %.2f to %.2f)'%(*o[0],*o[1])
for j,lab in enumerate(('upper edge','middle','lower edge')):
    x=A[:,j]; k=np.isfinite(x); print('\nX-ray read as the',lab)
    s,n,m=slides(sp,G[k,1],x[k]); print('  extra with X-ray, %d dots: %+.2f %s, %d of %d slides as strong'%(k.sum(),s,iv(sp,G[k,1],x[k]),n,m))
    for q,name in ((0,'17.6 GHz'),(1,'5 GHz')):
        w=k&np.isfinite(B[:,q]); e,xx,r=G[w,1],x[w],B[w,q]
        print('  %s, %d dots: extra with radio %+.2f | extra with X-ray %+.2f | radio with X-ray %+.2f | extra with radio, X-ray held %+.2f %s | extra with X-ray, radio held %+.2f %s'%(name,w.sum(),sp(e,r),sp(e,xx),sp(r,xx),part(e,r,xx),iv(part,e,r,xx),part(e,xx,r),iv(part,e,xx,r)))
print('\nTHE FALSE-COUNT TEST. Extra light made from the X-rays alone: each dot is its X-ray height times one number, plus that dot\'s own printed error, with the X-ray height itself misread by 20 in 100. 4,000 made-up outbursts.')
r=np.random.default_rng(3)
for j,lab in enumerate(('upper edge','middle','lower edge')):
    for q,name in ((0,'17.6 GHz'),(1,'5 GHz')):
        w=np.isfinite(A[:,j])&np.isfinite(B[:,q]); x,e,d,b=np.clip(A[w,j],0,None),G[w,1],G[w,2],B[w,q]; k=(e*x/d**2).sum()/(x*x/d**2).sum(); real=(sp(e,b),part(e,b,A[w,j]))
        m=[]
        for _ in range(4000):
            f=k*x*(1+.2*r.standard_normal(len(x)))+d*r.standard_normal(len(x)); m.append((sp(f,b),part(f,b,A[w,j])))
        m=np.array(m); print('  %s, X-ray %s: %.1f of extra for each unit of X-ray. Made-up match with radio, X-ray held: middle %+.2f, 95 of 100 in %+.2f to %+.2f. Real %+.2f, reached in %.1f of 100'%(name,lab,k,np.median(m[:,1]),*np.percentile(m[:,1],[2.5,97.5]),real[1],100*np.mean(m[:,1]>=real[1])))
        s,n,t=slides(part,e,b,A[w,j]); print('     sliding the extra along the row: %d of %d slides as strong'%(n,t))
print('\nBY NAME: the dots where the extra light is above 5, with the X-rays in the same 6 hours, each beside the highest dot of its kind')
for g1,x1 in zip(G,A):
    if g1[1]>5: print('  day %.2f (15 June 2015 is day 0): extra %.1f (error %.1f), %.0f in 100 of the highest | X-ray %.2f, %.0f in 100 of the highest'%(*g1,100*g1[1]/G[:,1].max(),x1[1],100*x1[1]/np.nanmax(A[:,1])))
print('\nTHE MOST THE X-RAYS COULD DO. Let them make all of the extra light at its brightest dot (day 11.79), and carry that rate to the other bright dots. Heights are on the figure\'s own scale, thousandths of a photon a square centimeter a second.')
b=G[:,1].argmax()
for j,lab in enumerate(('upper edge','middle','lower edge')):
    k=G[b,1]/A[b,j]; print('  X-ray read as the %s, rate %.2f:'%(lab,k),' | '.join('day %.2f X-rays could make %.1f, seen %.1f (error %.1f)'%(G[i,0],k*max(A[i,j],0),G[i,1],G[i,2]) for i in range(len(G)) if G[i,1]>5 and i!=b))
print('\nTHE X-RAY MATCH ITSELF, all 30 dots. The same made-up outbursts, extra light from the X-rays alone, 4,000 draws')
for j,lab in enumerate(('upper edge','middle','lower edge')):
    x=np.clip(A[:,j],0,None); e,d=G[:,1],G[:,2]; k=(e*x/d**2).sum()/(x*x/d**2).sum(); m=np.array([sp(k*x*(1+.2*r.standard_normal(len(x)))+d*r.standard_normal(len(x)),A[:,j]) for _ in range(4000)]); s=sp(e,A[:,j])
    print('  %s: real %+.2f, made-up middle %+.2f, 95 of 100 in %+.2f to %+.2f, as low as the real one in %.1f of 100'%(lab,s,np.median(m),*np.percentile(m,[2.5,97.5]),100*np.mean(m<=s)))
