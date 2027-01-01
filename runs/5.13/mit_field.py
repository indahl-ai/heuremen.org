# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,numpy as np,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
p=pymupdf.open(sys.argv[1])[7]; G=[g for g in p.get_drawings()]
X0,Y0=40+1010*72/230,40+498*72/230; X1,Y1=40+1648*72/230,40+816*72/230
I=[(len(g['items']),g['rect'],g.get('fill'),g.get('color')) for g in G if g['rect'].x0>X0-6 and g['rect'].x1<X1+3 and g['rect'].y0>Y0-3 and g['rect'].y1<Y1+6]
yt=sorted({round(r.y0,2) for n,r,f,c in I if r.height<.05 and .5<r.width<4 and r.x1<X0+1.5},reverse=True)
assert len(yt)==7,yt
k=np.polyfit(yt,np.arange(7)*200,1); print('arXiv:2507.01175, figure 4(f), page 8\naxis misfit %.2f microseconds'%abs(np.polyval(k,yt)-np.arange(7)*200).max())
xt=sorted({round(r.x0,2) for n,r,f,c in I if r.width<.05 and .5<r.height<4 and r.y0>Y1-3})
B=[r for n,r,f,c in I if f and 3<r.width<6 and r.height>1.5 and r.y0>Y0+12]; H=[r for n,r,f,c in I if r.height<.05 and 3<r.width<6]
out={}
for b in B:
    m=[h for h in H if abs(h.x0-b.x0)<.3 and b.y0+.05<h.y0<b.y1-.05]
    if not m: continue
    x=(b.x0+b.x1)/2; i=int(np.argmin([abs(t-x) for t in xt])); out.setdefault(i*10,{})['up' if x<xt[i]-.5 or (i==10) else 'down']=np.polyval(k,m[0].y0)
print('field in gauss, middle lifetime in microseconds going up, then coming back down')
for f in sorted(out): print('%4d  %6.0f  %s'%(f,out[f].get('up',float('nan')),'%6.0f'%out[f]['down'] if 'down' in out[f] else '     -'))
