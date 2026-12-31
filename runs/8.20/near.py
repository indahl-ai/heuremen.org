# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import numpy as np,json,re
from scipy.stats import spearmanr
a=np.load('f2.npy').astype(int); H,W=a.shape[:2]
dark=(a.sum(2)<200); rows=dark.mean(1); cols=dark[:int(H*.42)].mean(0)
print('frame rows',np.where(rows>.6)[0][:12],'frame cols',np.where(cols>.6)[0])

l=dark[20:320]; c=np.where(l.mean(0)>.5)[0]; print('frame columns',c, 'expected near 59 and 566'); x0=c[c<W/2].mean() if (c<W/2).any() else 59.2; x1=c[c>W/2].mean() if (c>W/2).any() else 566.4; px=(x1-x0)/15
ys=np.where(rows>.6)[0]; top=ys[0]
s=W/( (505.749-80.578)/612*1275 ); oy=100.9115/792*1650
Y=lambda r:.5-((r/s+oy)-263)/179.2
print('px a day %.2f, log at top frame %.2f'%(px,Y(top)))
blue=(a[...,2]-a[...,0]>45)&(a[...,2]>150); org=(a[...,0]-a[...,2]>90)&(a[...,0]>180)
lim=ys[ys>50][0]
def curve(m):
    o={}
    for x in range(int(x0)+2,int(x1)-1):
        r=np.where(m[top+3:lim-2,x])[0]+top+3; t=(x-x0)/px
        if t<3.6: r=r[r>top+75*s]
        if len(r): o[t]=10**np.mean([Y(k) for k in r])
    return np.array(sorted(o.items()))
B,O=curve(blue),curve(org)
print('17.6 GHz columns',len(B),'peak %.2f Jy at day %.2f'%(B[B[:,1].argmax(),1],B[B[:,1].argmax(),0]),'| 5 GHz columns',len(O))
t=open('~/work/seat/slow/star/v404_out.txt').read().split('every gamma dot')[1]
G=np.array([[float(v) for v in l.split()] for l in t.split('\n')[1:] if l.strip()])
def at(C,g,h): k=abs(C[:,0]-g)<=h; return (C[k,1].mean(),k.sum()) if k.sum()>=2 else (np.nan,k.sum())
print('\nday   extra  error | 17.6 GHz Jy within 3 h | 5 GHz Jy within 3 h')
T=[]
for g in G:
    b,o=at(B,g[0],.125),at(O,g[0],.125); T.append((*g,b[0],o[0])); print('%6.2f %6.2f %5.2f | %6.3f (%d) | %6.3f (%d)'%(*g,*b,*o))
T=np.array(T); np.save('T.npy',T)
for j,k in ((3,'17.6 GHz'),(4,'5 GHz')):
    for lab,sel in (('3 h',T),):
        P=sel[np.isfinite(sel[:,j])]; s=spearmanr(P[:,1],P[:,j])[0]; rg=np.random.default_rng(1)
        d=np.floor(P[:,0]+.5).astype(int);
        rot=[spearmanr(np.roll(P[:,1],i),P[:,j])[0] for i in range(1,len(P))]
        print('%s same hours: %d dots link %+.2f | %d of %d slides along the row as strong | leave one out %s'%(k,len(P),s,sum(abs(r)>=abs(s)-1e-9 for r in rot),len(rot),' '.join('%.2f:%+.2f'%(P[i,0],spearmanr(np.delete(P[:,1],i),np.delete(P[:,j],i))[0]) for i in range(len(P)))))

E=[l.split() for l in open('~/work/seat/slow/star/v404_out.txt') if re.match(r' +\d+ +\d+ +-?\d+\.\d\d +\d\.\d\d \|',l)]
D=np.array([[float(e[0]),float(e[2]),float(e[5]),float(e[6])] for e in E])
for j,k in ((2,'17.6 GHz'),(3,'5 GHz')):
    P=D[np.isfinite(D[:,j])]; s=spearmanr(P[:,1],P[:,j])[0]; n=len(P)
    rot=[spearmanr(np.roll(P[:,1],i),P[:,j])[0] for i in range(1,n)]
    rg=np.random.default_rng(3); out={}
    for b in (2,3,4):
        c=0
        for _ in range(4000):
            st=rg.integers(b); idx=[list(range(max(0,i),min(n,i+b))) for i in range(st-b,n,b)]; idx=[q for q in idx if q]; rg.shuffle(idx); c+=abs(spearmanr(P[sum(idx,[]),1],P[:,j])[0])>=abs(s)-1e-9
        out[b]=c/4000
    print('%s by day: link %+.2f | slides as strong %d of %d | blocks of 2, 3, 4 days: %s'%(k,s,sum(abs(r)>=abs(s)-1e-9 for r in rot),n-1,out))
print('\nOnly the bright stretch, days 5.5 to 12.9 (is it just the rise and the fall?)')
for j,k in ((3,'17.6 GHz'),(4,'5 GHz')):
    P=T[np.isfinite(T[:,j])&(T[:,0]>5.5)&(T[:,0]<12.9)]; s=spearmanr(P[:,1],P[:,j])[0]; n=len(P); rot=[spearmanr(np.roll(P[:,1],i),P[:,j])[0] for i in range(1,n)]
    print('%s: %d dots link %+.2f, slides as strong %d of %d, without 9.30 %+.2f'%(k,n,s,sum(abs(r)>=abs(s)-1e-9 for r in rot),n-1,spearmanr(*P[abs(P[:,0]-9.30)>.02][:,[1,j]].T)[0]))
print('radio seen at 17.6 GHz between days 10.1 and 11.4:'); print(' '.join('%.2f:%.2f'%tuple(b) for b in B if 10.1<b[0]<11.4))
