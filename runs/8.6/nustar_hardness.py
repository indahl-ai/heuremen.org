# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import pymupdf,sys,numpy as np
p=pymupdf.open(sys.argv[1])[17]
Y=lambda y:.35+(336.607-y)*(.10/(336.607-291.717)); X=lambda x:10000+(x-246.963)/(281.391-246.963)*1e4
print('check: 0.40 line reads %.4f, 60000 line reads %.0f'%(Y(314.179),X(419.068)))
def panel(y0,y1,f):
    P=[];
    for d in p.get_drawings():
        r=d['rect']
        if d['type']=='f' and r.width<1 and r.height<1 and y0<r.y0<y1 and 211<r.x0<420: P.append((X((r.x0+r.x1)/2),f((r.y0+r.y1)/2)))
    return np.array(sorted(P))
H=panel(283,345.5,Y); print('hardness dots inside the frame: %d, first at %.0f s, last at %.0f s; dots off the top or bottom of the frame are not drawn'%(len(H),H[0,0],H[-1,0]))
for a,b in((-2000,40000),(40000,60001),(-2000,5000),(5000,10000),(10000,16000),(16000,22000),(22000,27000),(27000,33000),(33000,39000),(39000,45000),(45000,51000),(51000,57000),(57000,61000)):
    k=(H[:,0]>=a)&(H[:,0]<b); print('%6d to %6d s: %3d dots, middle %.4f, mean %.4f +- %.4f'%(a,b,k.sum(),np.median(H[k,1]),H[k,1].mean(),H[k,1].std()/max(k.sum(),1)**.5))
