# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,sys,os,re,numpy as np
np.seterr(all='ignore')
from multiprocessing import Pool
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from fall import R,NB,dist
KS=(3,4,6,9)
def run(r):
    rng=np.random.default_rng(r+7); b=f'{R}/data/fire/ibm_marrakesh/run{r}'; m=json.load(open(b+'_meta.json')); z=np.load(b+'_results.npz'); q=np.array(m['all_q']); w={x['key']:x['pre_waits_realized_us'][0] for x in m['circuits']}
    f0=z['F0__L1']; f1=z['F1__L1']; c0=f0.mean(0); d=f1.mean(0)-c0; u=lambda a:((a-c0)*np.conj(d)).real/abs(d)**2; s=np.sqrt(u(f0).var(0)/2+u(f1).var(0)/2)
    a1=z['A9__L1']; isr=np.isfinite(a1).all(0)&(abs(a1).sum(0)>0); rd=[i for i in range(len(q)) if isr[i] and s[i]<1/3]
    E=lambda k,L:np.array([(2*u(z[f'{k}|{x}__L{L}'])-1).mean(0) for x in 'XY']); t0=E('T0',1); un=[i for i in range(len(q)) if not isr[i] and s[i]<.4 and np.hypot(*t0)[i]>.5]
    ph=lambda A:np.unwrap(np.array([np.arctan2(a[1],a[0]) for a in A]),axis=0)
    ts=[0,10,20,30]; wt=np.array([w[f'T{t}|X'] for t in ts]); pt=ph([E(f'T{t}',1) for t in ts]); sl=np.polyfit(wt,pt,1)[0]; ks=[1,2,3,4,6,9]; pk=ph([t0]+[E(f'K{k}',k+1) for k in ks]); T=np.degrees(np.polyfit([0]+ks,pk,1)[0]-sl*2.684)
    data={}
    for k in KS:
        for x in 'XY': data[k,x]=(np.stack([u(z[f'K{k}|{x}__L{l}'])[:,rd]>.5 for l in range(1,k+1)]).sum(0).astype(float),(2*u(z[f'K{k}|{x}__L{k+1}'])-1)[:,un])
    A={k:np.array([data[k,x][1].mean(0) for x in 'XY']) for k in KS}
    def fit(data):
        N=np.zeros((len(rd),len(un)));D=N.copy();Rr=N.copy();V=N.copy()
        for k in KS:
            for x in 'XY':
                M,Z=data[k,x]; M=M-M.mean(0); e=Z-Z.mean(0); c=M.T@e; v=(M**2).sum(0)[:,None]; a=-A[k][1] if x=='X' else A[k][0]; rr=A[k][0] if x=='X' else A[k][1]; iv=1/e.var(0); N+=a*c*iv; D+=a*a*v*iv; Rr+=rr*c*iv; V+=rr*rr*v*iv
        return np.degrees(N/D),np.degrees(1/np.sqrt(D)),Rr/V,1/np.sqrt(V)
    G=fit(data); dd=np.array([[dist(int(q[i])).get(int(q[j]),99) for j in un] for i in rd]); pl={}; no=~np.isfinite(G[0]); never=int(no.any(1).sum()); G=(np.where(no,0,G[0]),np.where(no,1e9,G[1]),np.where(no,0,G[2]),np.where(no,1e9,G[3])); dd=np.where(no,99,dd)
    for B in(0,.5,1):
        dt={}
        for k in KS:
            for x in 'XY':
                M,Z=data[k,x]; near=(dd<=2).astype(float); share=near/np.maximum(near.sum(0),1); turn=np.radians(B*T[un])*((M-M.mean(0))@share); a=-A[k][1] if x=='X' else A[k][0]; dt[k,x]=(M,A[k][0 if x=='X' else 1]+a*turn+rng.normal(size=Z.shape)*Z.std(0))
        pl[B]=np.nan_to_num(fit(dt)[0])
    return dict(run=r,rd=[int(q[i]) for i in rd],un=[int(q[i]) for i in un],T=T[un],g=G[0],e=G[1],never=never,rad=G[2],re=G[3],dd=dd,pl=pl)
def b_of(X,key,reach,excl1=False):
    g=[];T=[];W=[]
    for x in X:
        Gm=x['g'] if key is None else x['pl'][key]
        for j in range(len(x['un'])):
            i=np.where(x['dd'][:,j]<=reach)[0]
            if not len(i) or (excl1 and (x['dd'][i,j]==1).any()): continue
            g.append(Gm[i,j].sum()); T.append(x['T'][j]); W.append(1/(x['e'][i,j]**2).sum())
    g,T,W=map(np.array,(g,T,W)); ok=abs(T)<20; g,T,W=g[ok],T[ok],W[ok]; return (W*g*T).sum()/(W*T*T).sum(),1/np.sqrt((W*T*T).sum()),len(g),g,T,W
RUNS=[1121,1122,1123,1231,1232,1233,691,692,693,911,912,913,951,952,953]
if __name__=='__main__':
    with Pool(6) as p: X=p.map(run,RUNS)
    for x in X: near=x['dd'].min(0); print(x['run'],len(x['un']),'neighbors; whole turn per look, middle size, by links to the nearest read qubit:',{k:(int((near==k).sum()),round(float(np.median(abs(x['T'][near==k]))),2),'signed',round(float(np.median(x['T'][near==k])),2)) for k in(1,2,3,4) if (near==k).any()})
    print('\ng BY LINKS: pairs, weighted mean g, its width (1 sd), spread over width (1 = nothing there), same for coherence')
    for dd in(1,2,3,4,5):
        g=np.concatenate([x['g'][x['dd']==dd] for x in X]);e=np.concatenate([x['e'][x['dd']==dd] for x in X]);r=np.concatenate([(x['rad']/x['re'])[x['dd']==dd] for x in X]); print(f'  {dd}: {len(g)}, {(g/e**2).sum()/(1/e**2).sum():+.3f} deg, {1/np.sqrt((1/e**2).sum()):.3f}, {np.sqrt(((g/e)**2).mean()):.2f}; coherence {np.sqrt((r**2).mean()):.2f}; one pair\'s width, middle {np.median(e):.2f}')
    print('\nb: DOES THE TURN NEED THE QUBIT UP? (1 = yes, 0 = no)')
    for nm,reach,ex in(('neighbors with a read qubit within 2 links',2,False),('of those, none wired to one',2,True)):
        b,s,n,*_=b_of(X,None,reach,ex); print(f'  {nm}: b = {b:+.3f}, width {s:.3f}, {n} neighbor-runs; by run',[tuple(np.round(b_of([x],None,reach,ex)[:2],3)) for x in X],'; plants',{k:round(b_of(X,k,reach,ex)[0],2) for k in(0,.5,1)})
    U={}
    for x in X:
        for j,n in enumerate(x['un']): U.setdefault(n,[]).append((round(float(x['T'][j]),2),int(x['dd'][:,j].min())))
    print('\nWHOLE TURN BY NAME over 1.5 deg:',{f'q{n}':([a for a,_ in v],f'{v[0][1]} links') for n,v in sorted(U.items(),key=lambda k:-abs(np.median([a for a,_ in k[1]]))) if abs(np.median([a for a,_ in v]))>1.5})
    print('read qubits',[len(x['rd']) for x in X],'; of them never up in some count, so nothing to compare:',[x['never'] for x in X])
    print('HELD NAMES, whole turn a pulse by run (links to the nearest pulsed qubit):')
    for h in (13,15,111,113,115,119): print(f'  q{h}',[(x['run'],round(float(x['T'][x['un'].index(h)]),2),int(x['dd'][:,x['un'].index(h)].min())) for x in X if h in x['un']],'read in',[x['run'] for x in X if h in x['rd']])
    c=set.intersection(*[{(a,b) for i,a in enumerate(x['rd']) for j,b in enumerate(x['un']) if x['dd'][i,j]<=4} for x in X]); rows=[]
    for a,b in c:
        v=[(x['g'][x['rd'].index(a),x['un'].index(b)],x['e'][x['rd'].index(a),x['un'].index(b)]) for x in X]; W=sum(1/e**2 for _,e in v); mu=sum(g/e**2 for g,e in v)/W; rows.append((abs(mu)*np.sqrt(W),a,b,mu,1/np.sqrt(W),[round(g,2) for g,_ in v],int(X[0]['dd'][X[0]['rd'].index(a),X[0]['un'].index(b)]),round(float(np.mean([x['T'][x['un'].index(b)] for x in X])),2)))
    rows.sort(reverse=True); print(f'\nLOUDEST OF {len(rows)} PAIRS (over 4 widths: {sum(r[0]>4 for r in rows)}; chance expects about {len(rows)*6e-5:.2f})'); [print(f'  q{a} > q{b}, {l} links: g {mu:+.2f} ({s:.2f}) deg a look up, runs {v}; whole turn {t}') for _,a,b,mu,s,v,l,t in rows[:14]]
