# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys; sys.path.insert(0,'~/repo/lib')
src=open('~/work/seat/field/level.py').read().split("for c in ('fez','kingston','marrakesh'):")[0]; exec(src)
from scipy.optimize import minimize
from scipy.stats import spearmanr
import ibm_records as I
g=np.random.default_rng(84); C=('fez','kingston','marrakesh'); Y={}; LEFT={}; cls=None
RP=json.load(open('~/repo/arxiv_one_readout/reach_run/props_reach_ibm_kingston.json')) if __import__('os').path.exists('~/repo/arxiv_one_readout/reach_run/props_reach_ibm_kingston.json') else None
W=[w['qubits'] for w in RP['gates'] if len(w['qubits'])==2]; P={}
for q in range(156):
    r,c=divmod(q,20)
    if c<16: P[q]=(c,2*r)
for a,b in W:
    for u,v in ((a,b),(b,a)):
        if u%20>=16: P[u]=(P[v][0],2*(u//20)+1)
XY=np.array([P[q] for q in range(156)],float); nb={q:set() for q in range(156)}
for a,b in W: nb[a].add(b); nb[b].add(a)
def fit(y,R,wd):
    best=None
    for p in (1,2,3,4,6):
        F=(1/R**p).sum(1); M=np.c_[F/F.std(),wd,np.ones(len(y))]; x=np.linalg.lstsq(M,y,rcond=None)[0]
        for _ in range(60): s=1/np.maximum(np.abs(y-M@x),.02); x=np.linalg.lstsq(M*np.sqrt(s)[:,None],y*np.sqrt(s),rcond=None)[0]
        m=np.abs(y-M@x).mean()
        if best is None or m<best[0]: best=(m,p,x,y-M@x)
    return best
for c in C:
    J=json.load(open(A+'control_run/job_ibm_%s.json'%c)); z=np.load(A+'control_run/raw_ibm_%s.npz'%c); S=np.array(J['S']); n=len(S); J1=json.load(open(A+'deciding_runs/job_count_ibm_%s.json'%c)); assert list(S)==J1['info']['S']; Li=np.array(J1['info']['E'])
    T=turns(J1,np.load(A+'deciding_runs/raw_count_ibm_%s.npz'%c),S,(1,3),None); a=(3*T[1][0]+w(T[3][0]-3*T[1][0]))/3; t,e=arm(J,z,n,39,(0,1)); b=t+45*np.round((a-t)/45); ea=T[3][1]/3
    R=np.linalg.norm(XY[S][:,None]-XY[Li][None],axis=2); wd=np.array([len(nb[q]&set(Li)) for q in S]); ok=np.isfinite(a)&np.isfinite(b); print('\n%s: names %d, unreadable %s, wired to 0/1/2/3 lit: %s'%(c,n,['q%d'%q for q in S[~ok]],[int((wd==i).sum()) for i in range(4)]))
    cls=np.array(['%d_%.2f'%(i,j) for i,j in zip(wd,R.min(1))]); L=[]
    for lab,y in (('count run',a),('control run',b)):
        m,p,x,l=fit(np.where(ok,y,np.nanmedian(y)),R,wd); l=np.where(ok,l,np.nan); L.append(l); base=np.abs(y[ok]-np.median(y[ok])).mean(); print('  %-11s wire and distance explain %.0f in 100 of the spread (p %g, per wired lit qubit %+.2f)'%(lab,100*(1-m/base),p,x[1]))
    LEFT[c]=L; Y[c]=(a,b,ea,S,wd,R)
def deal(u,v,lab):
    k=np.isfinite(u)&np.isfinite(v); obs=spearmanr(u[k],v[k])[0]; d=[]; idx=np.where(k)[0]; G=[idx[cls[idx]==q] for q in np.unique(cls[idx])]
    for _ in range(5000):
        v2=v.copy()
        for h in G: v2[h]=v[g.permutation(h)]
        d.append(spearmanr(u[k],v2[k])[0])
    top=np.argsort(-np.nan_to_num(np.abs(u)+np.abs(v)))[:5]; k2=k.copy(); k2[top]=False
    print('  %-34s rank %+.2f on %d names, dealt as high %.4f | same side %d of %d | without its 5 biggest %+.2f'%(lab,obs,k.sum(),(np.array(d)>=obs).mean(),(np.sign(u[k])==np.sign(v[k])).sum(),k.sum(),spearmanr(u[k2],v[k2])[0]))
print('\nLEFTOVER, same chip, other job'); [deal(LEFT[c][0],LEFT[c][1],c) for c in C]
print('LEFTOVER, same spot, other chip (count run)'); [deal(LEFT[p][0],LEFT[q][0],p+' and '+q) for p,q in (('fez','kingston'),('fez','marrakesh'),('kingston','marrakesh'))]
S=Y['fez'][3]; Z=np.array([LEFT[c][0] for c in C]); E3=np.array([Y[c][2] for c in C]); same=(np.abs(np.sign(Z).sum(0))==3)&(np.abs(Z)>3*E3).all(0)&(np.abs(Z)>1).all(0)
print('\nTHE LINEUP: names left over the same way on all three chips, past 1 degree and 3 errors: %d'%same.sum())
for j in sorted(np.where(same)[0],key=lambda j:-np.abs(Z[:,j]).min()): print('  q%-3d left over fez %+.1f kingston %+.1f marrakesh %+.1f | wired to %d lit, nearest %.2f away | turn %s'%(S[j],*Z[:,j],Y['fez'][4][j],Y['fez'][5][j].min(),' '.join('%+.1f'%Y[c][0][j] for c in C)))
d=[]
for _ in range(5000):
    Q=Z.copy(); X=E3.copy()
    for r in (1,2):
        for q in np.unique(cls): h=np.where(cls==q)[0]; pr=g.permutation(h); Q[r,h]=Z[r,pr]; X[r,h]=E3[r,pr]
    d.append(((np.abs(np.sign(Q).sum(0))==3)&(np.abs(Q)>3*X).all(0)&(np.abs(Q)>1).all(0)).sum())
print('  dealt: middle %d, 95 in 100 up to %d, as many %.4f'%(np.median(d),np.quantile(d,.95),(np.array(d)>=same.sum()).mean()))
print('\nSUSPECTS on the leftover (rank; count run)')
for c in C:
    fs=I.files('ibm_'+c,until='202610212359') or I.files(c,until='202610212359')
    if not fs: print('  ',c,'no record found'); continue
    r=I.load(fs[-1]); qs=r.get('qubits') or r.get('properties',{}).get('qubits'); print('  ',c,'record',I._stamp(fs[-1]),'fields',sorted({p['name'] for p in qs[0]})[:12] if isinstance(qs,list) and isinstance(qs[0],list) else type(qs))
    if not (isinstance(qs,list) and isinstance(qs[0],list)): continue
    v=lambda q,nm:next((p['value'] for p in qs[q] if p['name']==nm),np.nan); Li=set(J1['info']['E'])
    X={'T1':[v(q,'T1') for q in S],'T2':[v(q,'T2') for q in S],'own pitch':[v(q,'frequency') for q in S],'pitch gap to wired lit':[min([abs(v(q,'frequency')-v(m,'frequency')) for m in nb[q]&Li] or [np.nan]) for q in S]}
    for nme,x in X.items():
        x=np.array(x,float); k=np.isfinite(x)&np.isfinite(LEFT[c][0])
        if k.sum()<=10: print('      %-24s NOT TESTED, not on this record (%d names)'%(nme,k.sum()))
        if k.sum()>10: print('      %-24s signed %+.2f, size %+.2f on %d'%(nme,spearmanr(x[k],LEFT[c][0][k])[0],spearmanr(x[k],np.abs(LEFT[c][0][k]))[0],k.sum()))
