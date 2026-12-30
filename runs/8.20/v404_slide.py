# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""8.20, the objection: two lights that both rise and fall over one outburst match anyway. So slide one along the other by whole 6-hour dots, wrapping, and also match only the change from each dot to the next. Dots and radio read by v404_own.py, unchanged. Defined after the data."""

import os,numpy as np
from scipy import ndimage as nd
from scipy.stats import spearmanr
D=os.path.expanduser('~/work/seat/slow/star/')
def img(f,p,S): return np.load(f'px_{p}.npy').astype(int)

a=img('1603.01169.pdf',4,4); red=(a[...,0]>170)&(a[...,1]<110)&(a[...,2]<110); dark=(a.sum(2)<330)
cols=np.where(dark.mean(0)>.55)[0]; rows=np.where(dark.mean(1)>.45)[0]; L,R=cols.min(),cols.max()
T,B=rows.min(),rows.max()
print('gamma frame px',L,R,T,B,a.shape)

sx=(R-L)/(1091-343); sy=(B-T)/(702-139); X=lambda c:192+((c-L)/sx+343-414)/((1091.5-414)/12)-188; Y=lambda r:(655-((r-T)/sy+139))/((655-185)/15)
red[:,R+3:]=0; red[:T]=0; red[B:]=0
core=nd.binary_opening(red,np.ones((int(6*sx),)*2)); lab,n=nd.label(core); G=[]
for i in range(1,n+1):
    y,x=np.where(lab==i); cx,cy=x.mean(),y.mean(); k=red[:,int(cx)-2:int(cx)+3].any(1); u=d=int(cy)
    while k[u-1]:u-=1
    while k[d+1]:d+=1
    G.append((X(cx),Y(cy),(Y(u)-Y(d))/2))
G=np.array(sorted(G)); print('gamma dots',len(G))

b=img('2206.09831.pdf',3,200/72); s=b.shape[1]/1181
print('radio picture',b.shape)
b=b[:int(660*s)]; yy,xx=np.mgrid[:b.shape[0],:b.shape[1]]; t=(xx/s-122.5)/((1092-122.5)/14); lf=.5-(yy/s-70)/((548-70)/2)
blue=(b[...,2]-b[...,0]>50); orange=(b[...,0]-b[...,2]>90)
box=(t>.05)&~((lf>.3)&(t<4.6))&(lf>-1.98)&(t<15)
def radio(m,t0,h,how):
    q=m&box&(abs(t-t0)<=h)
    c=[lf[:,j][q[:,j]].mean() for j in np.where(q.any(0))[0]]
    if len(c)<2: return np.nan
    c=np.array(c); return {'mean':np.log10((10**c).mean()),'median':np.median(c),'peak':c.max()}[how]
print('\n  day  511 light (err) | radio log Jy in its own 6 h, blue 17.6, orange 5.1, either')
for g in G: print('  %5.2f %6.2f (%.2f) | %6.2f %6.2f %6.2f'%(*g,*[radio(m,g[0],.125,'mean') for m in (blue,orange,blue|orange)]))

print(__doc__)
for nm,m in (('17.6',blue),('5.1',orange),('either',blue|orange)):
    for h in (.125,.25):
        z=np.array([(g[1],radio(m,g[0],h,'mean'),g[0]) for g in G]); z=z[np.isfinite(z[:,1])]; n=len(z); c=spearmanr(z[:,0],z[:,1])[0]
        w=np.array([spearmanr(z[:,0],np.roll(z[:,1],k))[0] for k in range(2,n-1)]); d=np.diff(z,axis=0); ok=d[:,2]<.6; e=spearmanr(d[ok,0],d[ok,1])
        print(f'  {nm:6} +-{h*24:.0f} h  {n} dots  match {c:+.2f} | slid 2 dots or more: highest {w.max():+.2f}, as strong {int((w>=c).sum())} of {len(w)} | change from dot to dot: {e[0]:+.2f} on {ok.sum()} steps, chance {e[1]:.3f}')
