# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,numpy as np,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
p=pymupdf.open(sys.argv[1])[15]; G=[(len(g['items']),g['rect']) for g in p.get_drawings() if g['rect'].x0>340 and 130<g['rect'].y0<290]
yt=sorted({round(r.y0,1) for n,r in G if n==1 and r.height<.1 and 3<r.width<4},reverse=True); xt=sorted({round(r.x0,1) for n,r in G if n==1 and r.width<.1 and 3<r.height<4})
assert len(yt)==4 and len(xt)==5,(yt,xt)
ky=np.polyfit(yt,[0,.2,.4,.6],1); kx=np.polyfit(xt,range(5),1)
print('arXiv:2302.12330, figure S5(b), PDF page 16\naxis misfit %.4f a second, %.4f ms'%(abs(np.polyval(ky,yt)-np.array([0,.2,.4,.6])).max(),abs(np.polyval(kx,xt)-np.arange(5)).max()))
caps=[r for n,r in G if n==1 and r.height<.1 and 7.5<r.width<8.5]; dots=sorted([r for n,r in G if n==8 and 5<r.width<7],key=lambda r:r.x0); V=[]
print('wait between readouts in ms, crossings a second, error bar from and to')
for r in dots:
    x=(r.x0+r.x1)/2; c=sorted(np.polyval(ky,q.y0) for q in caps if abs((q.x0+q.x1)/2-x)<.5); v=np.polyval(ky,(r.y0+r.y1)/2); V.append(v)
    print('%5.2f  %.2f  %.2f to %.2f'%(np.polyval(kx,x),v,c[0],c[-1]))
print('first %.2f; the other %d run %.2f to %.2f, average %.2f; first over average %.1f'%(V[0],len(V)-1,min(V[1:]),max(V[1:]),np.mean(V[1:]),V[0]/np.mean(V[1:])))
