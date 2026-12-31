# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""MAXI J1820+070: our beat beside the length of another team's average X-ray flare, day by day. Both come from the same telescope, so this checks the way of counting. Defined after the data.
Stretches H1 to H6 are the other team's own. A slide moves by days on the clock and never wraps. Ranges: 95%, 4000 redraws of 10-day blocks, not proven by a coverage run.
Usage: python3 flares.py flares_points.txt    (needs numpy and scipy)"""
import sys,numpy as np; from scipy.stats import spearmanr
R=np.array([[float(x) if x!='nan' else np.nan for x in l.split('\t')[:4]] for l in open(sys.argv[1]) if l[0] not in '#d']); print(__doc__)
def rk(q,c):
    k=np.isfinite(q[:,c]); return spearmanr(q[k,1],q[k,c])[0] if k.sum()>3 else np.nan
def flat(q,c):
    k=np.isfinite(q[:,c]); d,x,y=q[k,0],np.log(q[k,1]),np.log(q[k,c]); z=lambda s:s-np.polyval(np.polyfit(d,s,1),d); return spearmanr(z(x),z(y))[0]
def rng(q,c,f,seed):
    g=np.random.default_rng(seed); b=((q[:,0]-q[0,0])//10).astype(int); u=np.unique(b); o=[]
    for _ in range(4000):
        s=np.concatenate([q[b==i] for i in g.choice(u,len(u))]); o.append(f(s,c))
    return np.nanpercentile(o,[2.5,97.5])
P=(('H1',0,5),('H2',8,26),('H3',28,46.5),('H4',48,63),('H5',69,100),('H6',100,114.1),('after H6',114.1,200))
print('matched days',len(R));
for n,a,b in P:
    q=R[(R[:,0]>=a)&(R[:,0]<b)]; print('%-9s days %.1f to %.1f, %2d matched, beat %.2f to %.2f: rank soft %+.2f hard %+.2f'%(n,q[0,0],q[-1,0],len(q),q[0,1],q[-1,1],rk(q,2),rk(q,3)))
for lab,a,b in (('every matched day',0,200),('days 48 to 114',48,114.1),('days 8 to 26',8,26)):
    q=R[(R[:,0]>=a)&(R[:,0]<b)]
    for c,nm in ((2,'soft'),(3,'hard')):
        r=[rng(q,c,rk,s) for s in(1,2)]; print('%-18s %s n %d: rank %+.2f (%+.2f to %+.2f; second seed %+.2f to %+.2f) | steady change with days out of both %+.2f (%+.2f to %+.2f)'%(lab,nm,np.isfinite(q[:,c]).sum(),rk(q,c),*r[0],*r[1],flat(q,c),*rng(q,c,flat,1)))
print('slides, days 48 to 114, flares taken that many days later (+) or earlier (-): rank soft, hard, days left')
q=R[(R[:,0]>=48)&(R[:,0]<114.1)]; at={round(x[0],1):x for x in q}
for s in range(-30,31,3):
    m=[(x[1],at[round(x[0]+s,1)][2],at[round(x[0]+s,1)][3]) for x in q if round(x[0]+s,1) in at]; m=np.array(m); f=lambda c:spearmanr(m[:,0],m[:,c],nan_policy='omit')[0]
    print('  %+3d days: %+.2f %+.2f, %d'%(s,f(1),f(2),len(m)))
import datetime
for d in (48.5,61.5,99.5,112.5,8.5,25.5):
    x=R[np.argmin(abs(R[:,0]-d))]; print('day %.1f, %s: beat %.2f, soft flare %.2f s, hard %.2f s'%(x[0],(datetime.datetime(2018,3,12,12)+datetime.timedelta(x[0])).strftime('%-d %B %Y'),*x[1:]))
