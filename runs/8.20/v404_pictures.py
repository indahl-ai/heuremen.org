# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,numpy as np,pymupdf
A,B=(pymupdf.open(x) for x in sys.argv[1:3]); H=os.path.expanduser('~/repo/papers/findings/holes_butwhat/'); N=os.path.expanduser('~/work/seat/slow/rr_v4/'); X2=os.path.expanduser('~/work/night_20261230/shipping/v404_second/')
def put(p,save):
    os.makedirs(os.path.dirname(p),exist_ok=True)
    if os.path.exists(p): print('already there:',os.path.basename(p)); return
    save(p); print('made',os.path.basename(p))
def cut(g,k):
    r=g.get_image_rects(g.get_images()[0][0])[0]; x=g.get_pixmap(matrix=pymupdf.Matrix(k,k),clip=r,alpha=False); return np.frombuffer(x.samples,np.uint8).reshape(x.h,x.w,3)
def own(d,g):
    x=pymupdf.Pixmap(d,g.get_images()[0][0]); return x if x.n==3 else pymupdf.Pixmap(pymupdf.csRGB,x)
a,b=A[3],B[2]; x=own(B,b)
put(H+'px_4.npy',lambda p:np.save(p,cut(a,4))); put(H+'px_3.npy',lambda p:np.save(p,cut(b,200/72)))
put(N+'f2.npy',lambda p:np.save(p,np.frombuffer(x.samples,np.uint8).reshape(x.h,x.w,3)))
put(X2+'rad.png',lambda p:x.save(p))
for q in(X2+'p4_x147.jpeg',os.path.expanduser('~/work/seat/slow/star/v404_fig3.jpeg')): put(q,lambda p:open(p,'wb').write(A.extract_image(a.get_images()[0][0])['image']))
