# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys
from pypdf import PdfReader
import numpy as np
r=PdfReader(sys.argv[1])
a=[np.array(i.image).astype(float) for i in r.pages[14].images if i.name.startswith('Im0.')][0]
H,W,_=a.shape; d=255-a[:,:,0]
f=lambda px:3+(90.29+(px+.5)*(276.07-90.29)/W-100.04)*8/(260.00-100.04)
g=(H-np.arange(H)-.5)/H
q,ro=4.52852,9.0342
out=open(sys.argv[2],'w'); out.write('line\tstrength\tGHz\tdarkness_over_row\n')
print('arXiv:2506.24070')
print('picture',W,'by',H,'| one pixel =',round((f(1)-f(0))*1000,1),'MHz')
for n,lo,hi,rest in(("B'",318,338,8.17),("D'",356,376,ro),("no label",484,502,None),("I'",618,640,15.07)):
    X=[];Y=[];S=[]
    for y in range(H):
        s=d[y,lo:hi]-np.median(d[y,lo-12:hi+12]); k=int(s.argmax()); X.append(f(lo+k));Y.append(g[y]);S.append(s[k])
        out.write(f'{n}\t{g[y]:.4f}\t{X[-1]:.4f}\t{s[k]:.0f}\n')
    X,Y,S=map(np.array,(X,Y,S)); res=[]
    for cut in(30,60,100):
        m=S>cut
        if m.sum()>5:
            p=np.polyfit(Y[m],X[m],1); res.append(f'cut {cut}: {m.sum()} rows, zero strength {p[1]:.3f}, full {p[0]+p[1]:.3f}')
    m=S>60; low=Y[m].min() if m.any() else None
    print(n,'| faintest strength with darkness over 60:',None if low is None else round(low,3),'| at it',None if low is None else round(X[m][Y[m].argmin()],3),'GHz'); [print('   ',z) for z in res]
    if rest: print('    our sum:',round((rest+q)/2,3))
