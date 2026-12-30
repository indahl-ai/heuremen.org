# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,re,os,sys,collections,numpy as np
from multiprocessing import Pool
sys.path.insert(0,os.path.expanduser('~/repo/papers/findings/recount_1.59')); from recount import R,NB
def dist(s):
    d={s:0}; Q=collections.deque([s])
    while Q:
        a=Q.popleft()
        for b in NB[a]:
            if b not in d: d[b]=d[a]+1; Q.append(b)
    return d
def run(r):
    rng=np.random.default_rng(r); b=f'{R}/data/fire/ibm_fez/run{r}'; m=json.load(open(b+'_meta.json')); z=np.load(b+'_results.npz'); C={x['key']:x['n_looks'] for x in m['circuits']}; q=np.array(m['all_q'])
    f0=z['F0__L1']; f1=z['F1__L1']; c0=f0.mean(0); d=f1.mean(0)-c0; u=lambda a:(a-c0)*np.conj(d)/abs(d)**2
    s=np.sqrt(u(f0).real.var(0)/2+u(f1).real.var(0)/2); a1=z['A128__L1']; rd=[i for i in range(len(q)) if np.isfinite(a1[:,i]).all() and abs(a1[:,i]).sum()>0 and s[i]<1/3]
    out=dict(run=r,read=[int(q[i]) for i in rd]); V={}; own=[];par=[]
    for k in('A64','A96','A128'):
        n=C[k]; U=np.stack([u(z[f'{k}__L{l}'])[:,rd] for l in range(1,n+1)]); up=U.real>.5; alive=np.cumprod(up,0).astype(bool)
        for j in range(len(rd)):
            for t in range(9,n-2):
                fall=alive[t-1,:,j]&~up[t,:,j]&~up[t+1,:,j]&~up[t+2,:,j]; stay=alive[t+2,:,j]; nf,ns=fall.sum(),stay.sum()
                if nf<1 or ns<8: continue
                w=nf*ns/(nf+ns); D=U[t-8:t+3][:,fall].mean(1)-U[t-8:t+3][:,stay].mean(1); own.append((j,w,D[:,j]))
                for i in range(len(rd)):
                    if i!=j: par.append((j,i,w,D[:,i]))
    def pool(rows,key):
        g={}
        for x in rows: a=g.setdefault(key(x),[0,0]); a[0]+=x[-2]; a[1]=a[1]+x[-2]*x[-1]
        return {k:(v[1]/v[0],v[0]) for k,v in g.items()}
    O=pool(own,lambda x:x[0]); out['own']={int(q[rd[j]]):(v[0],v[1],float(s[rd[j]])) for j,v in O.items()}
    P=pool(par,lambda x:(x[0],x[1])); DD={j:dist(int(q[rd[j]])) for j in range(len(rd))}; out['par']={(int(q[rd[j]]),int(q[rd[i]])):(v[0],v[1],float(s[rd[i]]),DD[j].get(int(q[rd[i]]),99)) for (j,i),v in P.items()}

    T0=[u(z[f'T0|{x}__L1']).real.mean(0) for x in 'XY']; amp=np.hypot(T0[0]-.5,T0[1]-.5); un=[i for i in range(len(q)) if i not in rd and not(abs(a1[:,i]).sum()>0 and np.isfinite(a1[:,i]).all()) and s[i]<.4 and min(T0[0][i],T0[1][i])<.75 and amp[i]>.25]
    G=np.radians(np.arange(-20,20.01,.25)); arms=[k for k in(6,8,12,16,24,32)]; S={}
    for k in arms:
        for x in 'XY':
            U=np.stack([u(z[f'K{k}|{x}__L{l}'])[:,rd].real>.5 for l in range(1,k+1)]); S[k,x]=(U.sum(0),2*u(z[f'K{k}|{x}__L{k+1}'])[:,un].real-1)
    nb=[]
    for j in range(len(rd)):
        for c,i in enumerate(un):
            dd=DD[j].get(int(q[i]),99)
            if dd>4: continue
            def score(perm):
                tot=0
                for k in arms:
                    s_=0
                    for x,ph in(('X',1),('Y',1j)):
                        M,Z=S[k,x]; mm=M[:,j]; mm=mm[rng.permutation(len(mm))] if perm else mm; s_=s_+ph*(Z[:,c]@np.exp(-1j*np.outer(mm-mm.mean(),G)))
                    tot=tot+abs(s_)
                return tot
            a=score(False); g0=len(G)//2; no=[]
            for _ in range(12): v=score(True); no.append(v.max()-v[g0])
            nb.append((int(q[rd[j]]),int(q[i]),dd,float(np.degrees(G[a.argmax()])),float(a.max()-a[g0]),float(np.mean(no)),float(np.std(no))))
    out['nb']=nb; out['un']=len(un); return out
if __name__=='__main__':
    with Pool(3) as p: X=p.map(run,[901,902,903])
    import pickle; pickle.dump(X,open('fall.pkl','wb')); L=np.arange(-8,3)
    for x in X: print(x['run'],len(x['read']),'read qubits,',x['un'],'half-way neighbors,',len(x['nb']),'pairs within 4 links')
    print('\n1. OWN SIGNAL BEFORE THE FALL, falling less staying, in parts of the 0-to-1 gap x1000. looks from the fall:',L.tolist())
    for nm,f in(('along',np.real),('across',np.imag)):
        for x in X:
            A=np.array([f(v[0]) for v in x['own'].values()]); W=np.array([v[1] for v in x['own'].values()]); print(' ',nm,x['run'],'all',np.round(1000*(A*W[:,None]).sum(0)/W.sum()).astype(int).tolist(),'middle',np.round(1000*np.median(A,0)).astype(int).tolist(),'names up at -4..-2:',[(A[:,i]>0).sum() for i in(4,5,6)],'of',len(A))
    qs=sorted(set.intersection(*[set(x['own']) for x in X])); M=np.array([[np.real(x['own'][n][0][2:7]).mean() for n in qs] for x in X]); print('  by name, looks -6 to -2, along, x1000, each run:','; '.join(f'q{n} '+'/'.join(f'{1000*v:+.0f}' for v in M[:,i]) for i,n in enumerate(qs))); print('  run against run',np.corrcoef(M).round(2).tolist())
    print('\n2. PARTNER, z of falling less staying, by links; looks',L.tolist())
    for dd in((1,),(2,),(3,),(4,5,6),tuple(range(7,99))):
        for nm,f in(('along',np.real),('across',np.imag)):
            Z=np.array([f(v[0])*np.sqrt(v[1])/v[2] for x in X for v in x['par'].values() if v[3] in dd]);
            if len(Z): print(f'  {dd[0]}{"+" if len(dd)>1 else ""} links {nm:6s} {len(Z)} pair-runs, spread of z (1 = chance)',Z.std(0).round(2).tolist(),'mean',Z.mean(0).round(2).tolist())
    print('\n3. NEIGHBOR TURN BY LOOKS UP')
    K=[{(a,b):(d,g,(s-m)/max(sd,1e-9)) for a,b,d,g,s,m,sd in x['nb']} for x in X]; com=set.intersection(*map(set,K))
    for dd in(1,2,3,4):
        P=sorted(k for k in com if K[0][k][0]==dd); g=np.array([[k_[p][1] for p in P] for k_ in K]); zz=np.array([[k_[p][2] for p in P] for k_ in K])
        if not P: continue
        strong=[i for i in range(len(P)) if zz[:,i].min()>3]; print(f'  {dd} links: {len(P)} pairs; over chance by 3 in all three runs: {len(strong)}; in none: {(zz.max(0)<3).sum()}; middle lift over chance {np.median(zz):+.2f}; run-to-run',np.corrcoef(g).round(2)[np.triu_indices(3,1)].tolist() if len(P)>3 else '')
        print('     ',', '.join(f'q{P[i][0]}>q{P[i][1]} '+'/'.join(f'{v:+.1f}' for v in g[:,i]) for i in sorted(strong,key=lambda i:-zz[:,i].min())[:24]))
