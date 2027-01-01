# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,numpy as np,pymupdf
p=pymupdf.open(sys.argv[1])[3]; print('arXiv:1406.1769, page 4, figure 4')
g=p.get_drawings(); W=p.get_text('words')
lab={float(w[4]):(w[1]+w[3])/2 for w in W if w[4] in('0.1','0.2','0.3','0.4','0.5') and 60<w[0]<66 and w[1]<160}

ty=sorted({round((d['rect'].y0+d['rect'].y1)/2,2) for d in g if len(d['items'])==1 and d['rect'].height<.6 and .3<d['rect'].width<4 and 70<d['rect'].x0<80 and d['rect'].y0<172})
ax={}
for v,y in lab.items():
    c=[t for t in ty if abs(t-y)<4]
    if c: ax[v]=min(c,key=lambda t:abs(t-y))
print('axis marks used:',ax if len(ax)>2 else 'labels '+str(lab))
use=ax if len(ax)>2 else lab
k=np.polyfit(list(use.values()),list(use.keys()),1); print('axis misfit, ms: %.4f'%max(abs(np.polyval(k,y)-v) for v,y in use.items()))
R={}
for name,test in (('a, no field',lambda c:c[2]>.9 and c[0]<.1),('b, loose charges added',lambda c:c[0]>.9 and c[1]<.1),('c, cooled in a field',lambda c:.45<c[1]<.55 and c[0]<.1)):
    v=np.array([np.polyval(k,(d['rect'].y0+d['rect'].y1)/2) for d in g if len(d['items'])==8 and d.get('fill') and test(d['fill']) and d['rect'].width<3 and d['rect'].y0<172])
    q=np.percentile(v,[5,25,50,75,95]); R[name]=v
    print('\n%s: %d dots\n lowest %.3f, highest %.3f, highest over lowest %.1f\n mean %.3f, typical spread %.3f, spread over mean %.2f'%(name,len(v),v.min(),v.max(),v.max()/v.min(),v.mean(),v.std(ddof=1),v.std(ddof=1)/v.mean()))
    print(' middle %.3f; middle half %.3f to %.3f; middle nine tenths %.3f to %.3f (%.1f times)'%(q[2],q[1],q[3],q[0],q[4],q[4]/q[0]))
    s=np.abs(np.diff(v)); print(' dot to next stored dot, typical step %.3f'%np.median(s))
    u=len({(round((d['rect'].x0+d['rect'].x1)/2,2),round((d['rect'].y0+d['rect'].y1)/2,2)) for d in g if len(d['items'])==8 and d.get('fill') and test(d['fill']) and d['rect'].width<3 and d['rect'].y0<172})
    print(' above 0.2 ms, the line the authors use in their supplement: %d of %d stored dots (%d different places)'%((v>.2).sum(),len(v),u))
