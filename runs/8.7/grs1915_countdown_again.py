# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import csv,sys,numpy as np
H='~/repo/DISCO/holes/'
R=[r for r in csv.DictReader([l for l in open(H+'grs1915_dips.tsv') if l[0]!='#'],delimiter='\t') if r['cut'] in('','start')]
fs=128; g=np.exp(np.arange(np.log(1.5),np.log(12),.01)); Z={}
def spec(x,t,w):
    n=int(w*fs); a=int(t*fs)-n//2
    if a<0 or a+n>len(x): return None
    y=x[a:a+n]; k=np.arange(n); y=y/np.polyval(np.polyfit(k,y,3),k)-1; f=np.fft.rfftfreq(4*n,1/fs); P=np.abs(np.fft.rfft(y*np.hanning(n),4*n))**2/n
    cs=np.r_[0,np.cumsum(P)]; e=np.r_[f,f[-1]+f[1]]-f[1]/2; av=lambda q,h:(np.interp(q*h,e,cs)-np.interp(q/h,e,cs))/((q*h-q/h)/f[1])
    pk=lambda q:av(q,1.08)/((av(q/1.25,1.06)+av(np.minimum(q*1.25,60),1.06))/2)
    return np.log(np.maximum(pk(g),.05))+.4*np.log(np.maximum(pk(2*g),.05))
def ridge(S,step):
    n=len(g); D=(np.arange(n)[:,None]-np.arange(n)[None])*.01; C=-(D/step)**2/2; V=S[0]; B=[]
    for s in S[1:]: M=V[None]+C; j=M.argmax(1); B.append(j); V=M[np.arange(n),j]+s
    i=int(V.argmax()); p=[i]
    for j in B[::-1]: i=int(j[i]); p.append(i)
    return g[p[::-1]]
def run(x,a,e):
    L=[];S=[];left=6.
    while left<min(e-a-6,420):
        s=spec(x,e-left,min(max(5,.35*left),20))
        if s is not None: L.append(left);S.append(s)
        left*=1.08
    return (np.array(L),ridge(S,.05)) if len(L)>12 else (None,None)
def fit(L,F,p):
    X=np.column_stack([np.ones(len(L)),p(L)]);c=np.linalg.lstsq(X,F,rcond=None)[0];return c[1],np.sqrt(np.mean((F-X@c)**2))
def printed(L,F):
    o=[]
    for z in np.r_[0:60:.5]: p=(L+z)**(-3/7); c=(F@p)/(p@p); o.append(np.sqrt(np.mean((F-c*p)**2)))
    return min(o)
res=[]
for r in R:
    o=r['obs']
    if o not in Z: Z[o]=np.load(H+'raw/grs1915/xte/cache/'+o+'.npz')['fast'].sum(0).astype(float)
    x=Z[o];a,b=int(r['a']),int(r['b']);s=x[:len(x)//fs*fs].reshape(-1,fs).sum(1);w=range(max(b-6,2),min(b+7,len(s)-3));e=max(w,key=lambda i:s[i:i+2].mean()-s[i-2:i].mean())
    L,F=run(x,a,e)
    if L is None: print(r['row'],o,b-a,'s: short'); continue
    lo=L[F.argmin()]; k=(L>=6)&(L<=max(min(lo,300),40)); A,B,C=fit(L[k],F[k],np.log2),fit(L[k],F[k],lambda q:q),fit(L[k],F[k],lambda q:q**(-3/7)); PR=printed(L[k],F[k]); res.append((o,-A[0],A[1],B[1],C[1],b-a,F.min(),float(r['low_pitch']),PR))
    at=lambda t:F[abs(np.log(L/t)).argmin()]
    print(r['row'].rjust(3),o.ljust(16),'%5d s | at 100, 50, 25, 12, 6 s left: %s | lowest %.2f (our table %.2f) | per halving %.2f | miss even steps %.2f straight %.2f 3/7 %.2f'%(b-a,' '.join('%.1f'%at(t) if t<=L.max()*1.05 else ' - ' for t in(100,50,25,12,6)),F.min(),float(r['low_pitch']),-A[0],A[1],B[1],C[1]))
Q=np.array([x[1:] for x in res]); same=abs(Q[:,5]/Q[:,6]-1)<.12
for nm,m in(('every dip',np.ones(len(Q),bool)),('dips where my lowest is within 12 in 100 of our table',same),('the rest',~same)):
    if m.sum()<3: continue
    O=[res[i][0][:11] for i in np.flatnonzero(m)];v=[np.median(Q[m][[q==u for q in O],0]) for u in sorted(set(O))]
    print(nm,m.sum(),'| per halving middle %.2f, half %.2f to %.2f; by day %d: %.2f, half %.2f to %.2f | miss: even %.2f straight %.2f 3/7 %.2f | even closer than straight %d, than 3/7 %d'%(np.median(Q[m,0]),*np.percentile(Q[m,0],[25,75]),len(v),np.median(v),*np.percentile(v,[25,75]),*np.median(Q[m,1:4],0),(Q[m,1]<Q[m,2]).sum(),(Q[m,1]<Q[m,3]).sum()))
    print('     the published law, beat = c x (seconds left + z) to the -3/7: with a height of its own added, miss %.2f, even steps closer in %d; as printed, no height, miss %.2f, even steps closer in %d'%(np.median(Q[m,3]),(Q[m,1]<Q[m,3]).sum(),np.median(Q[m,7]),(Q[m,1]<Q[m,7]).sum()))
