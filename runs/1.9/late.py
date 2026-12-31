# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
g=np.random.default_rng(9)
def fit(x,k,s): return (x*k/s**2).sum()/(k*k/s**2).sum()
def one(name,L,parts,rule):
    ""
    g=np.random.default_rng(9)
    x,k,s,q=(np.concatenate([p[i] for p in parts]) for i in range(4)); u=np.unique(q); at={v:np.where(q==v)[0] for v in u}; v=fit(x,k,s)*L
    b=np.percentile([fit(x[i],k[i],s[i])*L for i in (np.concatenate([at[c] for c in g.choice(u,len(u))]) for _ in range(3000))],[2.5,97.5]); half=b[0]+.5>0; tenth=b[0]+.1>0
    print('  %-42s pulse %.2f, %2d qubits, late by %+.3f (%+.3f to %+.3f)%s | half a microsecond %s, a tenth %s'%(name,L,len(u),v,*b,', LATE' if b[0]>0 else ', the other way' if b[1]<0 else '','would show' if half else 'would hide','would show' if tenth else 'would hide')); return b[0]>0,b[1]<0,half,tenth
def readings(rule):
    out=[]
    good=lambda r,Ns:np.all([turn(r,N)[1]<{'readable':16.2,'every':1e9}[rule] for N in Ns],0)
    for c in ('fez','kingston','marrakesh'):
        d=A+'deciding_runs/'; j=json.load(open(d+'job_count_ibm_%s.json'%c)); z=np.load(d+'raw_count_ibm_%s.npz'%c); n=len(j['info']['S']); r=read(z,j['meta'],n,lambda m:(m['mode'],m['N'],m.get('setting',m.get('basis'))[0])); T={N:turn(r,N) for N in (1,3,9)}
        t1=T[1][0]; t3=3*t1+wrap(T[3][0]-3*t1); a=good(r,(1,3,9))&(abs(t3)>=9); q=np.where(a)[0]; out.append(one('%s, 21 October, one three and nine'%c,j['info']['L_dt']*.004,[(wrap(T[9][0]-3*t3)[a]/2,t3[a]/3,np.hypot(T[9][1],3*T[3][1])[a]/2,q),(wrap(T[3][0]-3*t1)[a]/2,t3[a]/3,np.hypot(T[3][1],3*T[1][1])[a]/2,q)],rule))
    for d,c,nm in (('length_run','fez','22 October'),('length_repeat/r2/fez','fez','23 October'),('length_run','kingston','22 October'),('length_repeat','kingston','repeat'),('length_repeat/r2/kingston','kingston','23 October'),('length_run','marrakesh','22 October')):
        if not os.path.exists(A+d+'/raw_ibm_%s.npz'%c): print('  %s, %s: its raw file is not in this folder. It is in our public archive, see archive.text'%(c,nm)); continue
        j,z=load(d,'ibm_'+c)
        for Ln in ('L1','L2'): r=read(z,j['meta'],len(j['S']),lambda m:(m['mode'],m['N'],m['basis'][0]) if m['arm']=='S' and m['length']==Ln else None); (a4,e4),(a8,e8)=turn(r,4),turn(r,8); a=good(r,(4,8))&(abs(a4/4)>=3); out.append(one('%s, %s, four and eight'%(c,nm),j['L_dt'][Ln]*j['dt']*1e6,[(wrap(a8-2*a4)[a],a4[a]/4,np.hypot(e8,2*e4)[a],np.where(a)[0])],rule))
    return np.array(out)
for rule in ('readable','every'):
    print('\n'+('Qubits we can read' if rule=='readable' else 'Every qubit in, however faint')); o=readings(rule); print('  %d readings: %d late, %d the other way. Half a microsecond would show in %d, a tenth in %d'%(len(o),*o.sum(0)))
