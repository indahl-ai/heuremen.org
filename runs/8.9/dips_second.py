# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,sys,numpy as np
H=os.path.join(sys.argv[1],''); FS=128; W=10*FS; tp=np.blackman(W); f=np.fft.rfftfreq(4*W,1/FS)
R=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'dips_second_list.json')))
def light(d): z=np.load(H+d['fold']+'cache/'+d['obs']+'.npz'); return z['fast'].astype(float),z['ok']
def read(d,roll=0):
    G,ok=light(d); nu=np.array(d['nu']); a,b=d['t0']*FS,d['t1']*FS; s,m=G[0],np.roll(G[1],roll); N=[];C=[];T=[]
    for i in range(max(0,a),min(b,len(s))-W+1,2*FS):
        if not ok[i:i+W].all() or s[i:i+W].mean()*FS<20: continue
        g=nu[min(len(nu)-1,int((i+W/2)/FS-d['t0']))]; X=[]
        for y in (s[i:i+W],m[i:i+W],(s+m)[i:i+W]): y=y/y.mean()-1; X.append(np.fft.rfft((y-np.polyval(np.polyfit(np.arange(W),y,1),np.arange(W)))*tp,4*W))
        j=(f>g*.75)&(f<g*1.33); p=np.convolve(abs(X[2])**2,np.ones(9)/9,'same'); n=f[j][p[j].argmax()]; q=abs(f-n)<=.12*n; c=(X[0][q]*np.conj(X[1][q])).sum()
        N.append(n); C.append(c); T.append(abs(c)/np.sqrt((abs(X[0][q])**2).sum()*(abs(X[1][q])**2).sum()))
    return np.array(N),np.array(C),np.array(T)
def ang(P):
    P=np.array([p for p in P if p!=0]); s=P.sum(); n=len(P)
    if n<3: return np.angle(s),np.nan
    e=np.array([np.angle((s-p)*np.conj(s)) for p in P]); return np.angle(s),np.sqrt((n-1)/n*((e-e.mean())**2).sum())
D=[]
for d in R:
    if d['sec']<6: continue
    N,C,T=read(d)
    if not len(N): D.append((d,N,C,np.nan,np.nan,0)); continue
    t,e=ang([C[i:i+10].sum() for i in range(0,len(C),10)]); D.append((d,N,C,t,e,abs(C.sum())/abs(C).sum()))
DATE={d['night']:d['date'] for d in R}
deep=[x for x in D if x[0]['stretch']>=.4]; print('dips read',len(D),'no 10 s window',sum(len(x[1])==0 for x in D),'| deep',len(deep))
print('DEEP DIPS: this program, then the first one (raw)')
for d,N,C,t,e,k in deep: print(f"  {DATE[d['night']]:12s} {d['t0']:6d} {d['flare']:10s} beat {np.mean(N) if len(N) else np.nan:5.2f} this {t:+.3f} ({e:.3f}) step {k:.2f} | first {d['turn'][0][0]:+.3f} ({d['turn'][0][1]:.3f}) step {d['coh']:.2f}")
v=[x for x in deep if x[3]==x[3]]; print('deep, low energies late in this program:',sum(x[3]<0 for x in v),'of',len(v),'| hard late by 2 errors:',[(DATE[x[0]['night']],x[0]['t0']) for x in v if x[3]>2*x[4]])
a=[x for x in D if x[3]==x[3]]; hi=[x for x in a if x[0]['coh']>=.5]; print('step .5 or more in the first program: low late in this one',sum(x[3]<0 for x in hi),'of',len(hi),'| under .5',sum(x[3]<0 for x in a if x[0]['coh']<.5),'of',len(a)-len(hi))
E=[1.5,2,2.5,3,3.5,4,5,6,8,12]
def row(n,L):
    o=[]
    for lo,hi in zip(E,E[1:]):
        P=[C[(N>=lo)&(N<hi)].sum() for d,N,C,*_ in L if len(N)]; P=[p for p in P if p!=0]
        if not P: o.append('   none        '); continue
        t,e=ang(P); o.append('%+.2f (%.2f) %2d'%(t,e,len(P)))
    print('  %-26s'%n+' | '.join(o))
print('SAME RATE'+' '*18,E)
era=lambda d:{'5134':1999,'5248':2002}.get(d['night'][:4],1996)
row('every dip',D)
for y in('all',1996,1999,2002):
    for w in('threw','none',"can't tell"): row(f'{y} {w}',[x for x in D if x[0]['flare']==w and (y=='all' or era(x[0])==y)])
print('SIGN CHECK, middle band of the real light moved 20 ms later: change in ms, deep dips'); q=[]
for d,N,C,t,e,k in deep[:12]:
    if len(N): n2,c2,_=read(d,round(.02*FS)); q.append(np.angle(c2.sum()*np.conj(C.sum()))/2/np.pi/np.mean(N)*1000)
print('  ',np.round(q,1),'put in',round(.02*FS)/FS*1000)
