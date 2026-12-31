# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np,csv
p='~/repo/DISCO/holes/grs1915_flip.tsv'
R=list(csv.reader(open(p),delimiter='\t')); h=R[0]; F=lambda r,c:float(r[h.index(c)]) if len(r)>h.index(c) and r[h.index(c)] not in('','nan') else np.nan
print('reads',{k:sum(r[h.index('read')]==k for r in R[1:]) for k in set(r[h.index('read')] for r in R[1:])})
U=[r for r in R[1:] if 'used' in r[h.index('read')] or r[h.index('read')] in('','yes','read')]
U=R[1:]
day=np.array([int(r[1]) for r in U]); g=lambda c:np.array([F(r,c) for r in U])
own,rel=g('over_own_start'),g('over_day_release'); mid,aft,late,early=g('hard_share_own_middle'),g('hard_share_20_to_60_s'),g('hard_share_60_to_120_s'),g('hard_share_6_to_20_s')
ok0=np.array([r[h.index('read')].strip() in('used','yes','') for r in U]); print('rows marked used',ok0.sum())
a=np.where(np.isfinite(aft),aft,early)
def v(x,m): d=day[m]; return 100*np.mean([x[m][d==u].mean() for u in np.unique(d)])
for nm,x,L in (('own start',own,.694),('day release',rel,.684)):
    for an,af in (('20 to 60 s after',a),('60 to 120 s after',np.where(np.isfinite(late),late,early))):
        ok=ok0&np.isfinite(x)&np.isfinite(mid)&np.isfinite(af); ch=af-mid
        for side,s in (('under',x<L),('over',x>=L)):
            m=ok&s; print(nm,an,side,L,m.sum(),'dips',len(np.unique(day[m])),'days | SOFTER by 5+ after: %.0f in 100 (plain %.0f) | HARDER by 5+ after: %.0f in 100 | middle hard share inside %.1f, after %.1f'%(v(ch<=-5,m),100*(ch[m]<=-5).mean(),v(ch>=5,m),np.median(mid[m]),np.median(af[m])))
        print('   all',ok.sum(),'on',len(np.unique(day[ok])))
