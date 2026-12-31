# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,collections,numpy as np
from t1_common import *
D=Data(sys.argv[1]); CH=sys.argv[2:]; SEEDS=(7,11)
def collect(chip):
    rows=[]
    for run in RUNS[chip]:
        R=D.load(chip,run); L=STATED[chip]; ps=pairs(R); roles=D.roles(chip,run)
        for a,ref,k in ps:
            rd=R.read(a); lit={D.patch(z) for z in rd}-{None}; pre=re.sub(r'D\d+$','',ref) if ref[0]!='E' else ''
            z='T0' if (ref[0]=='E' or pre+'T0' not in R.arms) else pre+'T0'; pre=z[:-2]
            t=k*L+(3.0*(k-1) if a[0]=='G' else 0)
            T=sorted((int(m.group(1)),x) for x in R.arms if (m:=re.fullmatch(re.escape(pre)+r'T(\d+)',x)))
            for q in range(R.nq):
                if q in rd or R.sep[q]<3: continue
                if not(.85<R.lv[z+'|X'][q]<1.1 and .85<R.lv[z+'|Y'][q]<1.1 and abs(R.lv[z+'|X'][q]-R.lv[z+'|Y'][q])<.08): continue
                r=dict(chip=chip,run=run,script=SCRIPT[run],q=q,arm=a,ref=ref,k=k,t=t,L=L,gap=t-k*L,pk=R.P[a][q],pd=R.P[ref][q],vk=R.V[a][q]/R.P[a][q]**2,vd=R.V[ref][q]/R.P[ref][q]**2,dist=D.links(q,rd),same=D.patch(q) in lit)
                for tm in (30,60,240):
                    S=[(t_,x) for t_,x in T if t_<=tm and R.P[x][q]>.05]
                    if tm>30 and max(s[0] for s in S)<=tm/2: continue
                    X=np.array([[1.,s[0]] for s in S]); Y=np.log([R.P[s[1]][q] for s in S]); W=np.array([R.P[s[1]][q]**2/R.V[s[1]][q] for s in S]); C=np.linalg.inv((X.T*W)@X); r[f'fit{tm}']=(C@(X.T@(W*Y)),C)
                rate=[s for s in T if 10<=s[0]<=60 and R.lv[s[1]+'|X'][q]>.5]
                r['rate']=float(np.log(R.P[z][q]/R.P[max(rate)[1]][q])/max(rate)[0]) if rate else np.nan
                rows.append(r)
        if roles is not None:
            em=set(roles['emitters']); rows=[r for r in rows if r['run']!=run or r['q'] in em]
    noroles={r['script'] for r in rows if D.roles(chip,r['run']) is None}
    for s in noroles:
        by=collections.defaultdict(set)
        for r in rows:
            if r['script']==s: by[r['run']].add(r['q'])
        ok=set.intersection(*by.values()); rows=[r for r in rows if r['script']!=s or r['q'] in ok]
    return rows
def est(sel,way,Lx=None,seed=7,B=3000):
    ""
    g=collections.defaultdict(list)
    for r in sel: g[(r['chip'],r['q'])].append(r)
    num=[];den=[];rate=[]
    for z,l0 in g.items():
        h=collections.defaultdict(list); n=d=0; b0=np.nanmedian([r['rate'] for r in l0])
        for r in l0: h[(r['run'],r['ref'])].append(r)
        for l in h.values():
            r=l[0]; L=r['L']*(Lx or 1); t=r['k']*L+r['gap']
            if way=='matched': y=np.mean([np.log(x['pk']/x['pd']) for x in l])+b0*(t-r['t']); v=sum(x['vk'] for x in l)/len(l)**2+r['vd']
            else:
                f=way.split('_')[1]
                if f not in r: continue
                b,C=r[f]; x0=np.array([1,t]); y=(np.mean([np.log(x['pk']) for x in l]) if way[0]=='K' else np.log(r['pd']))-x0@b; v=(sum(x['vk'] for x in l)/len(l)**2 if way[0]=='K' else r['vd'])+x0@C@x0
            n+=t*y/v; d+=t*t/v
        if d: num.append(n);den.append(d);rate.append(b0)
    if not num: return None
    num,den,rate=map(np.array,(num,den,rate)); m=-num.sum()/den.sum(); r0=np.nansum(rate*den)/den[np.isfinite(rate)].sum(); I=np.random.default_rng(seed).integers(0,len(num),(B,len(num))); b=-num[I].sum(1)/den[I].sum(1)
    return len(num),100*m/r0,100*np.quantile(b,.025)/r0,100*np.quantile(b,.975)/r0,1/r0/1.
def f(e): return 'none' if e is None else f"{e[0]:3d} neighbors  {e[1]:+5.1f}% [{e[2]:+.1f}, {e[3]:+.1f}]"
if __name__=='__main__':
    ALL=[]
    for c in CH:
        rs=collect(c); ALL+=rs; print(f'\n===== {c}, one readout stated at {STATED[c]} us, waits as built: k x {STATED[c]} us =====')
        for run in RUNS[c]:
            j=D.job(c,run); s=[r for r in rs if r['run']==run]; print(f"run {run}  job {j['job_id']}  {SCRIPT[run]:9s} readouts {sorted({r['k'] for r in s})}  neighbors {len({r['q'] for r in s})}")
        qs=sorted({r['q'] for r in rs}); print('neighbors:',' '.join(f'q{q}' for q in qs)); print('q84, q86, q144 among them:',sorted(set(qs)&HELD) or 'none')
        w=sorted({r['q'] for r in rs if r['dist']==1}); print('wired straight to a read qubit:',' '.join(f'q{q}' for q in w) or 'none')
        for sd in SEEDS:
            print(f'-- seed {sd}, 3000 draws over neighbors, 95%'); e=est(rs,'matched',seed=sd); print(f'matched waits, stated length     {f(e)}   lifetime waiting {e[4]:.0f} us')
            for n,s in (('  wired to a read qubit',[r for r in rs if r['dist']==1]),('  same patch as a read qubit',[r for r in rs if r['same']]),('  patch with no readout',[r for r in rs if not r['same']])): print(f'{n:32s} {f(est(s,"matched",seed=sd))}')
            for tm in (30,60,240): print(f'fitted line, waits to {tm:3d} us      {f(est(rs,f"K_fit{tm}",seed=sd))}   control, plain waits against the same line {f(est(rs,f"D_fit{tm}",seed=sd))}')
        print('-- if one readout really lasts longer than stated (seed 7)')
        for x in (1,2.28/2.18): print(f'{STATED[c]*x:.3f} us: matched {f(est(rs,"matched",x))}   fitted to 30 us {f(est(rs,"K_fit30",x))}   fitted to 60 us {f(est(rs,"K_fit60",x))}')
        print('-- by number of readouts, matched, seed 7:','; '.join(f"{k}: {(e:=est([r for r in rs if r['k']==k],'matched'))[1]:+.1f}% [{e[2]:+.1f}, {e[3]:+.1f}]" for k in sorted({r['k'] for r in rs})))
        print('   up to six readouts, matched:',f(est([r for r in rs if r['k']<=6],'matched')),'| seed 11',f(est([r for r in rs if r['k']<=6],'matched',seed=11)))
        print('-- by design, matched, seed 7:','; '.join(f"{s} {(e:=est([r for r in rs if r['script']==s],'matched'))[1]:+.1f}% [{e[2]:+.1f}, {e[3]:+.1f}] n={e[0]}" for s in sorted({r['script'] for r in rs})))
    if len(CH)>1:
        print('\n===== all four chips together =====')
        for sd in SEEDS:
            for n,s in (('all',ALL),('wired to a read qubit',[r for r in ALL if r['dist']==1]),('same patch',[r for r in ALL if r['same']]),('patch with no readout',[r for r in ALL if not r['same']]),('two links away',[r for r in ALL if r['dist']==2])): print(f'seed {sd}  {n:24s} matched {f(est(s,"matched",seed=sd))}')
