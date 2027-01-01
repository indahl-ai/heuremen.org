# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,pymupdf,random,statistics as st
d=pymupdf.open(sys.argv[1]); p=d[7]
W=[w for w in p.get_text('words')]
xl={w[4]:(w[0]+w[2])/2 for w in W if 505<w[1]<515 and w[4] in('2590','2600','2610','2620','2630','2640') and w[0]<300}
yl={w[4]:(w[1]+w[3])/2 for w in W if 376<w[1]<490 and 115<w[0]<120 and w[4] in('12','14','16','18','20','22')}
print('arXiv:1303.4080, PDF page 8, figure 4, left')
def line(m):
    k=[float(a) for a in m]; v=list(m.values()); s=st.covariance(v,k)/st.variance(v); return s,st.mean(k)-s*st.mean(v)
sx,ix=line(xl); sy,iy=line(yl)
pts=[]
for g in p.get_drawings():
    f=g.get('fill')
    if f and f[2]>.9 and f[0]<.1 and g['rect'].width<2:
        r=g['rect']; pts.append(((r.x0+r.x1)/2*sx+ix,(r.y0+r.y1)/2*sy+iy))
n=len(pts); X=[a for a,b in pts]; Y=[b for a,b in pts]
def c(P):
    return st.correlation([a for a,b in P],[b for a,b in P])
print('points',n,'heat %.1f to %.1f'%(min(X),max(X)),'light %.1f to %.1f'%(min(Y),max(Y)),'mean light %.2f'%st.mean(Y))
print('correlation %.2f'%c(pts),' rank %.2f'%st.correlation(X,Y,method='ranked'))
for seed in(1,2):
    R=random.Random(seed); b=sorted(c([R.choice(pts) for _ in pts]) for _ in range(10000)); print('bootstrap over events, 10000 draws, seed',seed,'95%% %.2f to %.2f'%(b[250],b[9749]))
R=random.Random(1); y=Y[:]; k=0
for _ in range(20000):
    R.shuffle(y); k+=st.correlation(X,y)>=c(pts)
print('shuffles at least this high',k,'of 20000')
s=st.covariance(X,Y)/st.variance(X); print('slope %.3f keV light per keV heat; plain scaling of light with energy would give %.4f'%(s,st.mean(Y)/2615))
for lo,hi in((2605,2628),(2607,2625),(2600,2617),(2610,2640)):
    q=[t for t in pts if lo<=t[0]<=hi]; print('only heat',lo,hi,len(q),'%.2f'%c(q))
o=[c(pts[:i]+pts[i+1:]) for i in range(n)]; print('leave one out %.2f to %.2f'%(min(o),max(o)))
