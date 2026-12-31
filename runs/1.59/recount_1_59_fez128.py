# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,collections,warnings,numpy as np
from t1_common import *
warnings.filterwarnings('ignore'); D=Data(sys.argv[1]); RS=[D.load('fez',r) for r in (901,902,903)]
def one(R,L,cut=8):
    rd=R.read('K1'); lit={D.patch(z) for z in rd}; g=R.lv; P=R.P;V=R.V
    E=[q for q in range(R.nq) if q not in rd and R.sep[q]>3 and .85<g['T0|X'][q]<1.1 and .85<g['T0|Y'][q]<1.1 and abs(g['T0|X'][q]-g['T0|Y'][q])<.08]
    al=[x for x in [(int(a[1:]),0,a) for a in R.arms if a[0]=='T']+[(int(a[1:])*L,1,a) for a in R.arms if re.fullmatch(r'K\d+',a)] if x[0]>=cut]; t=np.array([x[0] for x in al],float); r=np.array([x[1] for x in al]); out=[]
    for q in E:
        y=np.array([P[x[2]][q] for x in al]); s=np.array([V[x[2]][q] for x in al])**.5; b=np.array([-.03,.006,0.,0.])
        for i in range(60):
            m=np.exp(b[0]-b[1]*t+b[2]*t*t/1e3-b[3]*t*r); J=np.vstack([m,-m*t,m*t*t/1e3,-m*t*r]).T/s[:,None]; H=J.T@J
            try: st=np.linalg.solve(H+1e-9*np.diag(np.diag(H)),J.T@((y-m)/s))
            except np.linalg.LinAlgError: break
            b=b+(np.clip(st,-.02,.02) if i<8 else st)
            if np.abs(st).max()<1e-9: break
        try: C=np.linalg.inv(H)
        except np.linalg.LinAlgError: continue
        if np.isfinite(b).all() and C[3,3]>0: out.append((q,b[1],b[3],C[3,3]**.5,(((y-m)/s)**2).sum()/(len(y)-4),D.links(q,rd),D.patch(q) in lit))
    return rd,out
def pool(G,sel,seed):
    q=[k for k in G if sel(G[k][0])]
    if len(q)<3: return f'{len(q)} neighbors, too few'
    n=np.array([sum(x[2]/x[3]**2 for x in G[k]) for k in q]); d=np.array([sum(1/x[3]**2 for x in G[k]) for k in q]); g=np.array([np.mean([x[1] for x in G[k]]) for k in q]); r=(g*d).sum()/d.sum(); I=np.random.default_rng(seed).integers(0,len(q),(4000,len(q))); b=n[I].sum(1)/d[I].sum(1)
    return f"{len(q)} neighbors {100*n.sum()/d.sum()/r:+.1f}% [{100*np.quantile(b,.025)/r:+.1f}, {100*np.quantile(b,.975)/r:+.1f}]  lifetime waiting {1/r:.0f} us, beside readouts {1/(r+n.sum()/d.sum()):.0f} us"
def clock_length():
    ""
    g=collections.defaultdict(list); W=[int(w) for w in RS[0].D.nb]
    for R in RS:
        rd=R.read('K1'); lit={D.patch(z) for z in rd}; ang=lambda a:(2*R.lv[a+'|X']-1)+1j*(2*R.lv[a+'|Y']-1); z0=ang('T0')
        for q in W:
            if q in rd or D.patch(q) in lit or R.sep[q]<3 or abs(z0[q])<.6 or abs(R.lv['T0|X'][q])>.8 and abs(R.lv['T0|Y'][q])>.8: continue
            def line(xs):
                ts=[0.];th=[0.];w=[abs(z0[q])]
                for t,a in xs:
                    z=ang(a)[q]
                    if abs(z)<.3: break
                    v=np.dot(ts,th)/max(np.dot(ts,ts),1e-9)*t; th.append(v+np.angle(z*np.conj(z0[q])*np.exp(-1j*v))); ts.append(t); w.append(abs(z))
                return np.degrees(np.polyfit(ts,th,1,w=w)[0]) if len(ts)>=4 else None
            k=line([(n,f'K{n}') for n in (1,2,3,4,6,8,12)])
            if k is None: continue

            ts=[0.];th=[0.];w=[abs(z0[q])]
            for t in (10,20,30):
                z=ang(f'T{t}')[q]; v=np.radians(k)/1.66*t; th.append(v+np.angle(z*np.conj(z0[q])*np.exp(-1j*v))); ts.append(t); w.append(abs(z))
            g[q].append((np.degrees(np.polyfit(ts,th,1,w=w)[0]),k))
    x=np.array([np.mean([z[0] for z in l]) for l in g.values()]); y=np.array([np.mean([z[1] for z in l]) for l in g.values()]); f=lambda i:np.polyfit(x[i],y[i],1)[0]; n=len(x)
    if n<8: return None
    r=[f(np.random.default_rng(s).integers(0,n,n)) for s in range(2000)]; return f(np.arange(n)),np.quantile(r,.025),np.quantile(r,.975),n,x.min(),x.max()
if __name__=='__main__':
    for R in RS: print(f"run {R.run}  job {D.job('fez',R.run)['job_id']}  waits {sorted(int(a[1:]) for a in R.arms if a[0]=='T')} us  readouts {sorted(int(a[1:]) for a in R.arms if a[0]=='K')}")
    cl=clock_length(); print('length of one readout from the dark-patch clocks in these jobs:',None if cl is None else f'{cl[0]:.3f} us [{cl[1]:.3f}, {cl[2]:.3f}], {cl[3]} clocks, rates {cl[4]:+.1f} to {cl[5]:+.1f} deg/us')
    first=True
    for L,why in ((1.66,'stated'),(1.66*1.045,'4.5% longer'))+(((cl[0],'from the clocks'),(cl[1],'clocks, low end'),(cl[2],'clocks, high end')) if cl else ()):
        for cut in ((8,0) if why=='stated' else (8,)):
            G=collections.defaultdict(list)
            for R in RS:
                for x in one(R,L,cut)[1]: G[x[0]].append(x)
            if first:
                print('neighbors:',' '.join(f'q{q}' for q in sorted(G))); print('q84, q86, q144 among them:',sorted(set(G)&HELD) or 'none'); print('links to the nearest read qubit:',dict(sorted(collections.Counter(G[q][0][5] for q in G).items()))); first=False
                e=sorted(((sum(x[2]/x[3]**2 for x in G[q])/sum(1/x[3]**2 for x in G[q])/np.mean([x[1] for x in G[q]]),q) for q in G),key=lambda z:-abs(z[0]))[:4]; print('largest single neighbors:',', '.join(f'q{q} {100*v:+.0f}%' for v,q in e))
            for sd in ((3,11) if cut==8 else (3,)): print(f"one readout = {L:.3f} us ({why}), points from {cut} us, seed {sd:2d}: {pool(G,lambda x:True,sd)}")
            if why=='stated' and cut==8:
                for n,s in (('same patch as a read qubit',lambda x:x[6]),('patch with no readout',lambda x:not x[6])): print(f'    {n}: {pool(G,s,3)}')
