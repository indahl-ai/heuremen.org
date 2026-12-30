# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import map as M
import four as F, numpy as np, json
R=F.R; w=F.wrap; g=np.random.default_rng(89)
def patch(q,nb):
    if q%20>=16: q=min(nb[q])
    return (q%20)//4,(q//20)//2
print('PATCH OR PLAN: qubits within 2.3 on the plan, 4 or more wire steps, by whether a pulsed qubit shares their patch')
nbs={}
for c in F.CH:
    P=json.load(open(R+'reach_run/props_reach_ibm_%s.json'%c)); nb={q:set() for q in range(156)}
    for x in P['gates']:
        if len(x['qubits'])==2: a,b=x['qubits']; nb[a].add(b); nb[b].add(a)
    nbs[c]=nb
lit={}
for c in F.CH:
    J=json.load(open(R+'control_run/job_ibm_%s.json'%c)); lit[c,'q0']=J['K1']; lit[c,'ten']=J['K10']; J=json.load(open(R+'reach_run/job_reach_ibm_%s.json'%c)); [lit.__setitem__((c,'reach %d'%i),L['E']) for i,L in enumerate(J['info']['layouts'])]; J=json.load(open(R+'deciding_runs/job_distance_ibm_%s.json'%c)); lit[c,'distance ball']=J['info']['E_ball']
def E(r): t=r['tag']; return lit[r['c'],'q0' if t.startswith('q0') else 'ten' if t.startswith('ten') else t]
for nm,sel in(('close on plan, far by wire',lambda r:r['plan']<=2.3 and r['wire']>=4),('close on plan, near by wire',lambda r:r['plan']<=2.3 and r['wire']<=3),('farther than 2.3',lambda r:r['plan']>2.3)):
    for same in(True,False):
        L=[r for r in M.U if sel(r) and (patch(r['q'],nbs[r['c']]) in {patch(l,nbs[r['c']]) for l in E(r)})==same]; print('  %s, own patch %s: %s'%(nm,'lit' if same else 'dark',M.fr(L)))
for nm,t in(('distance ball, a run the patch lines were not drawn from',lambda r:r['tag']=='distance ball'),('q0 alone',lambda r:r['tag'].startswith('q0'))):
    for same in(True,False):
        L=[r for r in M.U if t(r) and (patch(r['q'],nbs[r['c']]) in {patch(l,nbs[r['c']]) for l in E(r)})==same]; print('  %s, own patch %s: %s; within 2.3: %s; farther: %s'%(nm,'lit' if same else 'dark',M.fr(L),M.fr([r for r in L if r['plan']<=2.3]),M.fr([r for r in L if r['plan']>2.3])))
print('\nNINE OVER THREE, 21 Oct count run, 39 lit')
def late(a,k,L):
    i=g.integers(0,len(a),(4000,len(a))); return a@k/(k@k)*L,*np.percentile((a[i]*k[i]).sum(1)/(k[i]**2).sum(1)*L,[2.5,97.5])
for c in F.CH:
    J=json.load(open(R+'deciding_runs/job_count_ibm_%s.json'%c)); z=np.load(R+'deciding_runs/raw_count_ibm_%s.npz'%c); S=np.array(J['info']['S']); L=J['info']['L_dt']*.004
    if 'setting' not in J['meta'][0]:
        for m in J['meta']: m['setting']={'X':'XX','Y':'YY'}.get(m['basis'],m['basis'])
    T={N:M.turn(J,z,len(S),N=N) for N in(1,3,9)}; held=np.isin(S,list(F.HELD[c])); t3=3*T[1][0]+w(T[3][0]-3*T[1][0]); t9=3*t3+w(T[9][0]-3*t3); sm=(abs(T[3][0])>9)&(abs(T[3][0])<40); read=(T[9][1]<15)&(T[3][1]<15)&(T[1][1]<15)
    for lab,k in(('13 held out',~held),('every seat',held|True)):
        a=k&read&(abs(t3)>=9); b=k&read&sm&(abs(t3-T[3][0])<1); r=t9[a]/t3[a]; r2=w(T[9][0])[b]/t3[b]; ci=lambda v:np.percentile(np.median(v[g.integers(0,len(v),(4000,len(v)))],1),[2.5,97.5]); s=np.hypot(T[9][1],3*T[3][1]); ok=abs(w(T[9][0]-3*t3))<=2*s
        print('  %s %s: %d neighbors, %.2f [%.2f, %.2f] | no lap picked %d, %.2f [%.2f, %.2f] | within 2 errors of three times %d; shuffled %d | off by 3 errors: %s'%(c,lab,a.sum(),np.median(r),*ci(r),b.sum(),np.median(r2),*ci(r2),ok[a].sum(),np.median([(abs(w(T[9][0][g.permutation(np.where(a)[0])]-3*t3[a]))<=2*s[a]).sum() for _ in range(500)]),', '.join('q%d %.1f'%(S[i],t9[i]/t3[i]) for i in np.where(a&(abs(w(T[9][0]-3*t3))>3*s))[0])))
print('\nLATE BY, microseconds: 8 pulses against twice 4, length runs, held out, neighbors over 3 degrees a pulse')
for c,ds in(('fez',['length_run','length_repeat/r2/fez']),('kingston',['length_run','length_repeat','length_repeat/r2/kingston']),('marrakesh',['length_run'])):
    for d in ds:
        J,z=F.load(d,c); S=np.array(J['S'])
        for m in J['meta']: m.setdefault('setting',{'X':'XX','Y':'YY'}.get(m.get('basis'),m.get('basis')))
        for Ln in('L1','L2'):
            L=J['L_dt'][Ln]*J['dt']*1e6; A,B=[M.turn(J,z,len(S),N=N,length=Ln,arm='S') for N in(4,8)]; k=A[0]/4; a=(abs(k)>=3)&(A[1]<12)&(B[1]<12)&~np.isin(S,list(F.HELD[c])); v=late(w(B[0]-2*A[0])[a],k[a],L); wd=(v[2]-v[1])/2; print('  %s %s %s, pulse %.2f: %d neighbors, late by %+.3f [%+.3f, %+.3f] | half a microsecond would %s, a tenth would %s'%(c,d,Ln,L,a.sum(),*v,'show' if .5>wd else 'be missed','show' if .1>wd else 'be missed'))
