# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,numpy as np,pymupdf
p=pymupdf.open(sys.argv[1])[1]; Z=600/72
pm=p.get_pixmap(dpi=600); A=np.frombuffer(pm.samples,np.uint8).reshape(pm.h,pm.w,pm.n)[:,:,:3].astype(float)
W=p.get_text('words')
xs=sorted([((w[0]+w[2])/2,float(w[4])) for w in W if w[4] in('-130','-120','-110')]); print('power labels found:',[(round(a,1),b) for a,b in xs])

e=[w for w in W if w[4]=='(e)'][0]
tr=[xs[i:i+3] for i in range(len(xs)-2) if [v for _,v in xs[i:i+3]]==[-130,-120,-110]] or [[q for q in xs if e[0]-6<q[0]<e[0]+75][:3]]
lab=min(tr,key=lambda t:abs(t[0][0]-e[0])); k=np.polyfit([a for a,_ in lab],[b for _,b in lab],1)
y={w[4]:(w[1]+w[3])/2 for w in W if w[4] in('0','100','200','300','400','500') and e[0]-95<w[0]<e[0]-65 and e[1]<w[1]<e[1]+80}
ky=np.polyfit(list(y.values()),[float(v) for v in y],1); print('time labels:',{a:round(b,1) for a,b in y.items()})
x0=np.polyval(np.polyfit([b for _,b in lab],[a for a,_ in lab],1),-132); x1=np.polyval(np.polyfit([b for _,b in lab],[a for a,_ in lab],1),-107)
rows=np.arange(int((min(y.values())+2)*Z),int((max(y.values())-2)*Z)); t=np.polyval(ky,rows/Z); res=[]
for c in np.arange(x0,x1,1.0):
    px=A[rows][:,int(c*Z):int((c+1)*Z)]; col=px.mean(1); dark=px.sum(2).min(1)<200
    s=col[:,0]-col[:,2]; ok=~dark&(np.abs(s)<400); best=None
    for per in np.arange(95,165,.1):
        M=np.c_[np.cos(2*np.pi*t/per),np.sin(2*np.pi*t/per),np.ones_like(t)][ok]; q,*_=np.linalg.lstsq(M,s[ok],rcond=None); r=((M@q-s[ok])**2).sum()
        if best is None or r<best[0]: best=(r,per)
    res.append((np.polyval(k,c+.5),best[1],1-best[0]/((s[ok]-s[ok].mean())**2).sum()))
res=np.array(res); base=np.median(res[res[:,0]<-123,1]); print('swing with almost no light: one full turn every %.1f ns (the figure sets 125)'%base)
print('power dBm, photons held, turn in degrees over 450 ns, degrees per photon, fit share')
for a,per,f in res:
    if a>-121: n=10**((a+133)/10); d=abs(360*450/per-360*450/base); print('%7.1f %5.0f %6.1f %6.2f %5.2f'%(a,n,d,d/n,f))
g=res[res[:,0]>-114]; n=10**((g[:,0]+133)/10); d=np.abs(360*450/g[:,1]-360*450/base); print('above about 80 photons: %.2f to %.2f degrees a photon, middle %.2f, %d columns'%((d/n).min(),(d/n).max(),np.median(d/n),len(n)))
