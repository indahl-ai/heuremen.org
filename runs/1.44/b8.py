# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,numpy as np
B=os.path.expanduser('~/repo/darkwave_daily'); g=np.random.default_rng(139); X={'kingston':{84,86,144},'marrakesh':{84,86,144,13,15,111,113,115,119}}
T={};
for c in X:
    F=sorted(glob.glob(f'{B}/day_*_ibm_{c}/kick_table_*.json')); J=[json.load(open(f)) for f in F]; qs=sorted({int(q) for j in J for q in j['kicks']}); T[c]={k:{q:np.array([np.nan if (v:=j['kicks'].get(str(q),{}).get(k)) is None else v for j in J],float) for q in qs} for k in('coherence_kept','deg_per_readout')}; R=set(map(int,J[-1]['readout'])); print(c,len(J),'fields',list(next(iter(J[0]['kicks'].values())))[:12])
rk=lambda v:np.argsort(np.argsort(v)).astype(float); sp=lambda a,b:np.corrcoef(rk(a),rk(b))[0,1]
xy=lambda q:(q%20,2*(q//20)) if q%20<16 else ((3 if (q//20)%2==0 else 1)+4*(q%20-16),2*(q//20)+1)
near=lambda q:min(np.hypot(xy(q)[0]-xy(r)[0],xy(q)[1]-xy(r)[1]) for r in R)<=2
def go(lab,keep):
    qs=[q for q in T['kingston']['coherence_kept'] if q in T['marrakesh']['coherence_kept'] and keep(q)]
    for k in('coherence_kept','deg_per_readout'):
        M={c:np.array([T[c][k][q] for q in qs]) for c in X}; med=lambda a:np.nanmedian(a,1); rel={c:sp(med(M[c][:,::2]),med(M[c][:,1::2])) for c in X}; full={c:2*r/(1+r) for c,r in rel.items()}; x,y=med(M['kingston']),med(M['marrakesh']); r=sp(x,y); b=g.integers(0,len(qs),(4000,len(qs))); ci=np.percentile([sp(x[i],y[i]) for i in b],[2.5,97.5])
        print(f"  {lab} {k}: n {len(qs)} | odd against even days, kingston {rel['kingston']:.2f} marrakesh {rel['marrakesh']:.2f} | between processors {r:+.2f} [{ci[0]:+.2f}, {ci[1]:+.2f}] | most it could read {np.sqrt(full['kingston']*full['marrakesh']):.2f}")
go('every seat in',lambda q:True); go('set-aside out',lambda q:q not in X['marrakesh']); go('set-aside out, a pulsed qubit within two places',lambda q:q not in X['marrakesh'] and near(q))
for c in X: print(c,'kept least',[(q,round(float(np.nanmedian(v)),3)) for q,v in sorted(T[c]['coherence_kept'].items(),key=lambda t:np.nanmedian(t[1]))[:8]])
print('q147 kingston, each day',np.round(T['kingston']['coherence_kept'][147],2))
