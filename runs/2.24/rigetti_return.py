# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
d=pymupdf.open(sys.argv[1]); T=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb00','ff').replace('- ','') for p in d]
print('arXiv:2403.07836')
for p,w in((5,'The ZZ crosstalk between the qubit pair manifests as a beating in the Ramsey measurement, at a frequency proportional to the crosstalk magnitude'),(5,'the system undergoes a rapid loss of fidelity far exceeding the simple dephasing rate'),(6,'35.6\u00b1 1.8 kHz'),(6,'39.1 \u00b1 0.3 kHz'),(6,'The slightly higher measurement uncertainty on the beating frequency is attributed to the larger number of fit parameters in the model, and reduced signal strength over the time frame')):
    print('page %d:'%p,w.replace('\u00b1','give or take') if w in T[p-1] else 'NOT FOUND '+w)
g=d[13]; D=g.get_drawings()
for name,x0,x1 in(('neighbor in 1',74,210),('neighbor in both',240,380),('neighbor in 0',408,546)):
    R=pymupdf.Rect(x0,100,x1,186); S=[x for x in D if R.contains(x['rect'])]
    mid=lambda r:((r.x0+r.x1)/2,(r.y0+r.y1)/2)
    yt=sorted({round(mid(x['rect'])[1],2) for x in S if x['type']=='s' and x['rect'].height==0 and .8<x['rect'].width<1.2}); xt=sorted({round(mid(x['rect'])[0],2) for x in S if x['type']=='s' and x['rect'].width==0 and .8<x['rect'].height<1.2})
    assert len(yt)==5 and len(xt)==9,(name,yt,xt)
    P=sorted(((mid(x['rect'])[0]-xt[0])/(xt[8]-xt[0])*40,1-2*(mid(x['rect'])[1]-yt[0])/(yt[4]-yt[0])) for x in S if x['type']=='fs' and len(x['items'])==16)
    print('\n%s: %d dots'%(name,len(P)))
    st=10/3
    for k in range(12):
        v=[abs(z) for t,z in P if k*st<=t<(k+1)*st]
        if v: print('  %4.1f to %4.1f microseconds: %.2f (%d dots)'%(k*st,(k+1)*st,max(v),len(v)))
    for c in(14,25,38): print('  a step of the same width centered on %d: %.2f'%(c,max(abs(z) for t,z in P if abs(t-c)<=st/2)))
