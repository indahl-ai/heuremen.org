# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""

import sys,pymupdf,numpy as np
pymupdf.TOOLS.mupdf_display_errors(False)
doc=pymupdf.open(sys.argv[1]); page=doc[13]
white=[d['rect'] for d in page.get_drawings() if d.get('fill') and min(d['fill'])>.95 and 200<d['rect'].y0<350]
panels=sorted((r for r in white if r.width>100),key=lambda r:r.x0)
print('chart                              pairs  marked  average  largest  all pairs added up')
def say(name,v): print(f'{name:34s} {len(v):5d}  {int((v>.005).sum()):6d}  {v.mean():7.3f}  {v.max():7.3f}  {v.sum():8.1f}')
V=[]
for name,p in zip(('their simulation, no crosstalk','marrakesh, no readouts','marrakesh, with readouts'),panels):
    sq=[r for r in white if r.width<12 and p.x0<(r.x0+r.x1)/2<p.x1]; n=23; assert len(sq)==n*n
    x=np.array([(r.x0+r.x1)/2 for r in sq]); y=np.array([(r.y0+r.y1)/2 for r in sq]); s=np.array([r.width for r in sq])
    i=np.rint((y-y.min())/(y.max()-y.min())*(n-1)).astype(int); j=np.rint((x-x.min())/(x.max()-x.min())*(n-1)).astype(int)
    M=np.zeros((n,n)); M[i,j]=s; M=(M/np.median(np.diag(M)))**2; v=M[np.triu_indices(n,1)]; V.append(v); say(name,v)
img=[i for i in page.get_image_info(xrefs=True) if i['bbox'][0]>400][0]; px=pymupdf.Pixmap(doc,img['xref'])
if px.n>3 or px.alpha: px=pymupdf.Pixmap(pymupdf.csRGB,px)
I=np.frombuffer(px.samples,np.uint8).reshape(px.height,px.stride)[:,:px.width*px.n].reshape(px.height,px.width,px.n)[:,:,:3].mean(axis=2)
gray=abs(I-128)<14; xs=np.where(gray.mean(axis=0)>.3)[0]; ys=np.where(gray.mean(axis=1)>.3)[0]; n=18
a,b,c,d=xs[0],xs[-1]+1,ys[0],ys[-1]+1; w,h=(b-a)/n,(d-c)/n; M=np.zeros((n,n))
for i in range(n):
    for j in range(n):
        M[i,j]=np.clip((I[int(c+i*h)+2:int(c+(i+1)*h)-1,int(a+j*w)+2:int(a+(j+1)*w)-1]-128)/127,0,1).mean()
say('early Heron, January 2024, readouts',((M+M.T)/2)[np.triu_indices(n,1)])
b,c=V[1],V[2]; print('marrakesh: marked in both',int(((b>.005)&(c>.005)).sum()),'| only with readouts',int(((b<=.005)&(c>.005)).sum()),'| only without',int(((b>.005)&(c<=.005)).sum()))
print('The first three charts are drawn shapes, so their sizes are exact. The January 2024 chart is a picture, so its sizes are good to a few hundredths.')
