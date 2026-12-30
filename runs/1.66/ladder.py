# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,os,sys,numpy as np
F=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/ibm_')

S3=[('K','D0','T0'),('S1','D1','T0'),('SH','DH','T0')]
SETS={'kingston 1191':('kingston',(1191,1192,1193),S3,(1,2,3,4,6,9)),
 'fez 1081':('fez',(1081,1082,1083),[('K','D','T0')],(1,2,3,4,6,9)),
 'pittsburgh 1031':('pittsburgh',(1031,1032,1033),[('K','D','T0')],(1,2,3,4,6,9)),
 'aachen 1091':('aachen',(1091,1092),[('K','D','T0')],(1,2,3,4,6,9)),
 'kingston 1201':('kingston',(1201,1202,1203),S3,(1,2,4)),
 'kingston 1211':('kingston',(1211,1212,1213),[(f'P{r}L',f'P{r}D','T0') for r in'012'],(1,2,4)),
 'kingston 1251':('kingston',(1251,1252,1253),[('M1L','M1D','M1T0')],(1,2,4)),
 'kingston 1261':('kingston',(1261,1262,1263),[('PA','PD','PT0'),('PB','PD','PT0'),('PC','PD','PT0')],(1,2,4)),
 'kingston 1291':('kingston',(1291,1292,1293),[('K','D0','T0'),('KR','D0','T0')],(1,2,4)),
 'pittsburgh 1271':('pittsburgh',(1271,1272,1273),[('S0L','D','T0'),('S1L','D','T0')],(1,2,4)),
 'pittsburgh 1281':('pittsburgh',(1281,1282,1283),S3,(1,2,4))}
class Run:
    def __init__(s,c,r):
        s.z=np.load(f'{F}{c}/run{r}_results.npz'); s.aq=[int(x) for x in json.load(open(f'{F}{c}/run{r}_meta.json'))['all_q']]; s.L={}
        for f in s.z.files:
            a,l=f.rsplit('__L',1); s.L[a]=max(s.L.get(a,0),int(l))
        f0,f1=s.raw('F0'),s.raw('F1'); s.c=f0.mean(0); s.d=f1.mean(0)-s.c
    def raw(s,k): return np.asarray(s.z[f'{k}__L{s.L[k]}'])
    def u(s,k): return ((s.raw(k)-s.c)*np.conj(s.d)).real/abs(s.d)**2
def fold(Q,V,ns):
    None
    g=Q.mean(0); e=np.sqrt(V.sum(0))/len(Q)
    if ns[-1]!=9: return g,e,None,None
    i=[ns.index(n) for n in(1,2,3,4)]; return g,e,g[-1]-g[i].mean(0),np.sqrt(e[-1]**2+(e[i]**2).sum(0)/16)
def load(name):
    c,rs,arms,ns=SETS[name]; R=[Run(c,r) for r in rs]; n0=min(len(r.aq) for r in R); aq=R[0].aq; assert all(r.aq==aq for r in R)
    ok=np.ones(n0,bool)
    for r in R:
        for t0 in {a[2] for a in arms}:
            x,y=[r.u(f'{t0}|{h}').mean(0) for h in'XY']; ok&=(x>.8)&(y>.8)&(abs(x-y)<.12)
    ix=np.where(ok)[0]; T=[];D=[]
    for r in R:
        for tr,dk,_ in arms:
            for h in'XY': T.append([r.u(f'{tr}{n}|{h}')[:,ix] for n in ns]); D.append([r.u(f'{dk}{n}|{h}')[:,ix] for n in ns])
    return [aq[i] for i in ix],ns,T,D
def stat(T,D,ns):
    Q=np.array([[t.mean(0)-d.mean(0) for t,d in zip(a,b)] for a,b in zip(T,D)]); V=np.array([[t.var(0)/len(t)+d.var(0)/len(d) for t,d in zip(a,b)] for a,b in zip(T,D)]); return Q,V
if __name__=='__main__':
    mode=sys.argv[1]
    for name in (sys.argv[2:] or SETS):
        q,ns,T,D=load(name)
        if mode=='plant':
            rng=np.random.default_rng(66); EFF={'nothing':[0]*6,'q47 ladder':[0,0,0,.005,.013,.035],'steady 1.5':[.015]*6}
            for lab,ef in EFF.items():
                op=cl=en=0; tot=0
                for _ in range(40):
                    A=[[d[rng.integers(0,len(d),len(d))]+ef[j if len(ns)==6 else j] for j,d in enumerate(b)] for b in D]; B=[[d[rng.integers(0,len(d),len(d))] for d in b] for b in D]
                    g,e,l,le=fold(*stat(A,B,ns),ns); tot+=len(q)
                    if l is not None: op+=(l>3*le).sum(); cl+=(l<-3*le).sum()
                    en+=(abs(g[-1])>3*e[-1]).sum()
                print(f'{name} {lab}: opens {op}/{tot} closes {cl}/{tot}  gain at {ns[-1]} past 3 widths {en}/{tot}')
            continue
        Q,V=stat(T,D,ns); g,e,l,le=fold(Q,V,ns); k=len(Q); sc=np.sqrt((((Q-Q.mean(0))**2)/V).sum(0)/(k-1))
        print(f'\n== {name}: {len(q)} names start up, {k} pairs per name; pair scatter over shot error, middle name {np.median(sc):.2f}')
        o=np.argsort(-(l if l is not None else g[-1]));
        if l is not None: print(f'   opens {(l>0).sum()} closes {(l<0).sum()}; past 3 widths: '+(', '.join(f'q{q[i]} {100*l[i]:+.1f} ({l[i]/le[i]:+.1f})' for i in o if abs(l[i])>3*le[i]) or 'none')+f'; all names together {100*l.mean():+.2f}±{100*np.sqrt((le**2).sum())/len(q):.2f}')
        print(f'   gain at {ns[-1]}: more {(g[-1]>0).sum()} less {(g[-1]<0).sum()}; past 3 widths: '+(', '.join(f'q{q[i]} {100*g[-1][i]:+.1f} ({g[-1][i]/e[-1][i]:+.1f}, {(Q[:,-1,i]>0).sum()}/{k})' for i in o if abs(g[-1][i])>3*e[-1][i]) or 'none'))
        for i in o: print(f'   q{q[i]:<3} '+' '.join(f'{n}:{100*x:+.1f}' for n,x in zip(ns,g[:,i]))+f' ±{100*e[-1][i]:.1f} up {(Q[:,-1,i]>0).sum()}/{k}'+(f' LATE {100*l[i]:+.1f}±{100*le[i]:.1f}' if l is not None else ''))
