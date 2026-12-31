# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import csv,numpy as np
D='~/repo/DISCO/holes/'
rd=lambda f:list(csv.DictReader([l for l in open(D+f) if l[0]!='#'],delimiter='\t')); fl=lambda r,c:float(r[c]) if r.get(c) not in(None,'','nan') else np.nan
R=rd('grs1915_hump.tsv'); E=rd('grs1915_every.tsv'); S={}
for r in E:
    if fl(r,'beat_share')>=.6: S[int(float(r['day']))]=S.get(int(float(r['day'])),0)+1
for k in('hard','soft'):
    X=[r for r in R if r['kind']==k]; d=np.array([int(float(r['day'])) for r in X]); q=np.array([fl(r,'hump_pitch')/fl(r,'pitch_its_soft_light_calls_for') for r in X]); G=np.array([fl(r,'gain') for r in X]); own=np.array([u in S for u in d])
    sw=np.array([fl(r,'hump_swing_in_100') for r in X]); print(k,'swing middle %.1f in 100'%np.nanmedian(sw))
    for nm,m in(('days with a standing beat',own),('days without',~own)):
        for lo in(0,20,100):
            a=m&np.isfinite(q)&(G>=lo); U=np.unique(d[a])
            if len(U)<5: continue
            x=np.array([np.average(np.log(q[a&(d==u)]),weights=np.maximum(G[a&(d==u)],.1)) for u in U]); x=np.exp(x); print('  ',nm,'gain',lo,'+',a.sum(),len(U),'days: middle %.2f half %.2f to %.2f; within 15 in 100: %d'%(np.median(x),*np.percentile(x,[25,75]),(abs(np.log(x))<np.log(1.15)).sum()))
