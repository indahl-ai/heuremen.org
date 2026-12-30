# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,collections,numpy as np
os.environ['HELD']=sys.argv[1]; sys.argv=['x']; sys.path.insert(0,'~/work/check_c/last_ride/logic/ll87'); import own87 as O
R,nb=O.rows(); B=O.cut(nb=nb); g=np.random.default_rng(87)
def wires(q,E):
    seen={q};f={q};k=0
    while not f&E: f={n for x in f for n in nb[x]}-seen; seen|=f; k+=1
    return k
T=collections.defaultdict(lambda:[0,0]); names=[]
for c,a,q,t,e,r,E in R:
    w=wires(q,E)
    if w>=4:
        p=min(O.D[q,m] for m in E); k=('q0 alone' if a=='q0' else 'other layouts','4-5' if w<6 else '6+','plan <=2.3' if p<=2.3 else 'plan >2.3'); T[k][1]+=1; T[k][0]+=O.loud((c,a,q,t,e,r))
        if w>=6 and O.loud((c,a,q,t,e,r)): names.append(f'{c} {a} q{q} {w} wires plan {p:.1f} {t:+.1f}({e:.1f})')
print('set-aside out' if os.environ['HELD']=='1' else 'every seat in'); [print('  ',k,'%d of %d'%tuple(v)) for k,v in sorted(T.items())]; print('  6+ by name:',names)
U=[x for x in R if B[x[2]] is not None]; I=np.array([any(B[m]==B[x[2]] for m in x[6]) for x in U]); L=np.array([O.loud(x) for x in U])
for nm,key in(('run',[x[0]+x[1] for x in U]),('qubit',[x[2] for x in U]),('patch',[str(B[x[2]]) for x in U])):
    u,ix=np.unique(key,return_inverse=True); M=np.array([[ (L&I)[ix==i].sum(),I[ix==i].sum(),(L&~I)[ix==i].sum(),(~I)[ix==i].sum()] for i in range(len(u))]); s=M[g.integers(0,len(u),(4000,len(u)))].sum(1); print(f'   resampled by {nm} ({len(u)}): lit {np.percentile(s[:,0]/s[:,1],[2.5,97.5]).round(3)} dark {np.percentile(s[:,2]/s[:,3],[2.5,97.5]).round(4)}')
