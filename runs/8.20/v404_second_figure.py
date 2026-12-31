# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import numpy as np,json
from PIL import Image,ImageDraw
from scipy import ndimage as nd
S=__import__('os').path.expanduser('~/work/night_20261230/shipping/v404_second/')
im=Image.open(S+'p4_x147.jpeg').convert('RGB'); a=np.asarray(im).astype(int); R,G,B=a[...,0],a[...,1],a[...,2]; H,W=R.shape
tx=lambda x:192+(x-143.0)/60.85; yl=lambda y:(560.75-y)/100.85; yr=lambda y:(560.6-y)/33.61
red=(R>150)&(G<115)&(B<115)&(np.arange(W)[None,:]<868)

core=nd.binary_opening(red,nd.generate_binary_structure(2,1),iterations=4); L,n=nd.label(core); dots=[]
for i in range(1,n+1):
    y,x=np.where(L==i)
    if len(y)<60: continue
    cx,cy=x.mean(),y.mean(); c=int(round(cx)); col=red[:,max(0,c-1):c+2].any(1); yy=int(round(cy)); t=yy
    while t>0 and (col[t-1] or col[t-2]): t-=1
    b=yy
    while b<H-3 and (col[b+1] or col[b+2]): b+=1
    row=red[yy-1:yy+2].any(0); l=c
    while l>0 and row[l-1]: l-=1
    r=c
    while r<W-1 and row[r+1]: r+=1
    dots.append(dict(t=tx(cx),v=yr(cy),up=(cy-t)/33.61,dn=(b-cy)/33.61,half_h=(r-l)/2/60.85*24,px=cx,py=cy,area=int(len(y))))
dots.sort(key=lambda d:d['t']); print(len(dots),'dots'); [print('%.2f  %5.2f  +%.2f -%.2f  halfwidth %.1f h area %d'%(57000+d['t'],d['v'],d['up'],d['dn'],d['half_h'],d['area'])) for d in dots]

dark=(a.mean(2)<135)&(R-G<50); dark[:,:69]=0; dark[:,872:]=0; dark[:8]=0; dark[602:]=0
for x,y,X,Y in ((70,30,870,57),(86,88,190,114),(250,88,354,114),(582,88,684,114)): dark[y:Y+1,x:X+1]=0
g=[(197.0,243.0),(363.0,432.0),(528.0,574.0),(688.0,723.0)]
cur=np.full((W,3),np.nan)
for x in range(80,868):
    y=np.where(dark[:,x])[0]
    if len(y)==0: continue
    cur[x]=yl(y.max()),yl(y.min()),len(y)
redcol=np.array([red[:,x].any() for x in range(W)])
hi=np.where(np.isnan(cur[:,1]),np.nan,cur[:,1]-.012); lo=np.where(np.isnan(cur[:,0]),np.nan,cur[:,0]+.012); mid=(hi+np.minimum(lo,hi))/2
ingap=np.zeros(W,bool)
for l,r in g: ingap[int(l):int(r)+1]=1
np.savez(S+'x3.npz',t=tx(np.arange(W)),hi=hi,mid=mid,gap=ingap); json.dump(dots,open(S+'dots.json','w'))
o=im.resize((W*2,H*2),Image.LANCZOS); d=ImageDraw.Draw(o)
for x in range(80,868):
    if not np.isnan(mid[x]):
        for v,c in ((hi[x],(0,170,255)),(mid[x],(0,200,0))): Y=560.75-v*100.85; d.rectangle([2*x-1,2*Y-1,2*x+1,2*Y+1],fill=c)
for q in dots: d.ellipse([2*q['px']-5,2*q['py']-5,2*q['px']+5,2*q['py']+5],outline=(255,255,0),width=2); d.line([2*q['px']+14,2*(q['py']-q['up']*33.61),2*q['px']+14,2*(q['py']+q['dn']*33.61)],fill=(255,0,255),width=2)
o.save(S+'check3.png')
