# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,json,numpy as np
np.set_printoptions(legacy='1.25',suppress=True)
DARK=3.008; LIT=2.18; RUNS=(1201,1202,1203)
if len(sys.argv)>2:
    F=sys.argv[1].rstrip('/')+'/'; W=sorted(int(q) for q in json.load(open(F+'roles.json'))['witness_of']); o=['run arm neighbor X X_error Y Y_error']
    for r in RUNS:
        z=np.load(F+'run%d_results.npz'%r); last={}
        for k in z.files:
            a,b=k.split('__L'); last[a]=max(last.get(a,0),int(b))
        g=lambda a:np.asarray(z['%s__L%d'%(a,last[a])])[:,W].astype(complex)
        c=g('F0').mean(0); d=g('F1').mean(0)-c; s=lambda a:2*np.real((g(a)-c)*np.conj(d))/abs(d)**2-1
        for a in sorted({k[:-2] for k in last if k[-2:]=='|X' and k[0] in 'KGSDE'}):
            x,y=s(a+'|X'),s(a+'|Y'); n=len(x)**.5
            for i,q in enumerate(W): o.append('%d %s %d %.5f %.5f %.5f %.5f'%(r,a,q,x[:,i].mean(),x[:,i].std()/n,y[:,i].mean(),y[:,i].std()/n))
    open(sys.argv[2],'w').write('\n'.join(o)+'\n'); sys.exit('table written, %d rows'%(len(o)-1))
Z=[l.split() for l in open(sys.argv[1]).read().split('\n')[1:] if l]; W=sorted({int(l[2]) for l in Z}); P=[{} for _ in RUNS]; at={q:i for i,q in enumerate(W)}
for l in Z:
    for h,m,s in (('X',3,4),('Y',5,6)): P[RUNS.index(int(l[0]))].setdefault(l[1]+'|'+h,np.zeros((2,len(W))))[:,at[int(l[2])]]=float(l[m]),float(l[s])
def means(rng=None): return [{a:(v[0] if rng is None else v[0]+rng.normal(size=len(W))*v[1]) for a,v in p.items()} for p in P]
GR=np.arange(-180,180,.1)
DG=np.arange(-59.8,59.8,.05)
FIT=np.zeros(len(W))
def read(M,st,plant=0.):
    hv=lambda m,a:m[a+'|X']-1j*m[a+'|Y']; n=len(W); lit=np.zeros(n); dk=np.zeros(n); S=0
    for m in M:
        for k in (1,2,4):
            z=hv(m,'K%d'%k if st=='0' else 'S%s%d'%(st,k))*np.conj(hv(m,'D%s%d'%(st,k))); S=S+np.real(z[:,None]*np.exp(1j*np.radians(k*GR))[None])
    lit=GR[S.argmax(1)]; T=0; FIT[:]=S.max(1)/np.maximum(sum(abs(hv(m,'K%d'%k if st=='0' else 'S%s%d'%(st,k))*hv(m,'D%s%d'%(st,k))) for m in M for k in (1,2,4)),1e-9)
    for m in M:
        for k in (2,4):
            z=hv(m,'G%s%d'%(st,k))*np.conj(hv(m,'E%s%d'%(st,k)))*np.conj(hv(m,'K%d'%k if st=='0' else 'S%s%d'%(st,k)))*hv(m,'D%s%d'%(st,k))
            z=z*np.exp(-1j*np.radians(plant*lit/LIT*(k-1)*DARK)); T=T+np.real(z[:,None]*np.exp(1j*np.radians((k-1)*DARK*DG))[None])
    return lit/LIT,DG[T.argmax(1)]
def report(st,name,B=400):
    L,D=read(means(),st); fit=FIT.copy(); out=[]; r=np.random.default_rng(1); bo=[read(means(r),st) for _ in range(B)]; bl=np.array([b[0] for b in bo]); bd=np.array([b[1] for b in bo])
    wid=lambda a:(np.quantile(a,.84,axis=0)-np.quantile(a,.16,axis=0))/2; clear=np.where((abs(L)*LIT>2)&(abs(L)>3*wid(bl)))[0]
    print('\n%s: %d neighbors watched, %d turn past 2 degrees a pulse and three errors in the light'%(name,len(W),len(clear)))
    for i in clear[np.argsort(-abs(L[clear]))]: print('   q%-4d in the light %6.2f deg/us | in the dark %+6.2f deg/us (%+.2f to %+.2f) | fit %.2f'%(W[i],L[i],D[i],*np.quantile(bd[:,i],[.025,.975]),fit[i]))
    for lab,I in (('the clear turners',clear),('without q131',clear[np.array(W)[clear]!=131]),('every neighbor watched',np.arange(len(W)))):
        s=np.sign(L[I]); sh=lambda l,d,J:(np.sign(l[J])*d[J]).sum()/abs(l[J]).sum(); ci=[]
        for seed in (1,2):
            g=np.random.default_rng(seed); x=[]
            for j in range(B): J=g.choice(I,len(I)); x.append(sh(bl[j],bd[j],J))
            ci.append('%.1f to %.1f'%tuple(100*np.quantile(x,[.025,.975])))
        print('   %s, dark rate as a share of the lit rate: %.1f in 100, 95%% range %s (second seed %s)'%(lab,100*sh(L,D,I),*ci))
        if lab[4]=='c':
            b=np.median(s*D[I]); print('   middle of the clear turners by name: %+.2f deg/us in the dark, %d above zero and %d below'%(b,(s*D[I]>0).sum(),(s*D[I]<0).sum()))
            for p in (0,.1,.5,1.): l,d=read(means(),st,p); print('   planted %3.0f in 100 added, reads %.1f more'%(100*p,100*(sh(l,d,I)-sh(L,D,I))))
            o=[sh(*read([m],st),I) for m in means()]; print('   run by run, in 100:',[round(100*x,1) for x in o])
report('0','PULSED QUBITS AT 0'); report('1','PULSED QUBITS AT 1'); report('H','PULSED QUBITS HALFWAY')
