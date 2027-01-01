# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,collections,numpy as np,pymupdf
p=pymupdf.open(sys.argv[1])[12]; print('arXiv:1608.08752, supplement page 7, figure 5')

tx=sorted({round(d['rect'].x0,1) for d in p.get_drawings() if len(d['items'])==1 and d['rect'].width<.1 and 1<d['rect'].height<3 and 300<d['rect'].x0 and d['rect'].y1<205})
ty=sorted({round(d['rect'].y0,1) for d in p.get_drawings() if len(d['items'])==1 and d['rect'].height<.1 and 1<d['rect'].width<3 and 300<d['rect'].x0 and d['rect'].y1<205},reverse=True)
assert len(tx)==7 and len(ty)==8,(tx,ty)
gx=np.arange(7.); gy=np.arange(8)*.2
kx=np.polyfit(tx,gx,1); ky=np.polyfit(ty,gy,1)
print('axis marks: across 0 to 6 GHz, up 0 to 1.4 microseconds; misfit %.4f and %.4f'%(abs(np.polyval(kx,tx)-gx).max(),abs(np.polyval(ky,ty)-gy).max()))
name={(1,0,0):'30',(0,.5,0):'0',(0,0,0):'5',(0,0,1):'15',(.75,.75,0):'-15',(0,.75,.75):'-5'}
P=collections.defaultdict(list)
for d in p.get_drawings():
    r=d['rect']; f=d.get('fill')
    if not f or r.x0<300 or r.y1>200 or not .5<r.width<3 or not .5<r.height<3 or len(d['items'])<4: continue
    c=min(name,key=lambda q:sum((a-b)**2 for a,b in zip(q,f)))
    P[name[c]].append((np.polyval(kx,(r.x0+r.x1)/2),np.polyval(ky,(r.y0+r.y1)/2)))
for lo,hi in ((4.5,5.5),(2.5,3.5)):
    print('\nbetween %.1f and %.1f GHz\nfield (thousandths of a gauss), dots, middle lifetime (microseconds), lowest, highest'%(lo,hi))
    for n in ('-15','-5','0','5','15','30'):
        t=np.array([y for x,y in P[n] if lo<=x<=hi])
        if len(t): print('%4s %4d %.2f %.2f %.2f'%(n,len(t),np.median(t),t.min(),t.max()))
