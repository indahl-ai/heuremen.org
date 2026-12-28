"""A layout LL87 never used: the 'ball' of 22 Oct (39 lit at the top of the chip), three chips. Patch rule fixed 24 Dec, applied as is. Then every other box of the same size beside it."""
import own87 as o,json,numpy as np,hs
R0,nb=o.rows(); R=[]
for c in('fez','kingston','marrakesh'):
    J=json.load(open(o.A+'2026-10-22-deciding-runs/job_distance_ibm_%s.json'%c)); z=np.load(o.A+'2026-10-22-deciding-runs/raw_distance_ibm_%s.npz'%c); S=J['info']['S_ball']
    t,e,r=o.turn(z,J['meta'],len(S),dict(layout='ball',N=8)); R+=[(c,'ball',q,t[k],e[k],r[k],frozenset(J['info']['E_ball'])) for k,q in enumerate(S) if q not in hs.held(c)]
print('rows',len(R))
for dy in(0,1):
    for dx in range(4):
        B=o.cut(dx,dy,nb=nb); U=[x for x in R if B[x[2]] is not None]; i=[x for x in U if any(B[m]==B[x[2]] for m in x[6])]; d=[x for x in U if x not in i]; L=lambda y:'%d of %d'%(sum(map(o.loud,y)),len(y))
        print('REAL PATCH' if dx==dy==0 else 'cols+%d rows+%d'%(dx,dy),'| lit',L(i),'| dark',L(d),'| dark and loud:',[(x[0][0],x[2],round(float(x[3]),1),round(float(x[4]),1)) for x in d if o.loud(x)])
B=o.cut(nb=nb); print('lit rows by name:',[(x[0][0],x[2],round(float(x[3]),1),'LOUD' if o.loud(x) else '') for x in R if B[x[2]] is not None and any(B[m]==B[x[2]] for m in x[6])])
near=lambda x:min(o.D[x[2],m] for m in x[6]); d=[x for x in R if B[x[2]] is not None and not any(B[m]==B[x[2]] for m in x[6]) and near(x)<=4.3]; print('dark but within 4.3:',len(d),'loud',sum(map(o.loud,d)))
