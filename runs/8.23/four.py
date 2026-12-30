# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""MAXI J1820+070: FOUR NICER VISITS NOBODY HERE HAD OPENED, told ahead by the other 85 or so. Written 30 Dec 2026 before the four landed. Their dates were known; their light, color and beat weren't.
The beat = the frequency with half of all the flicker's power under it (same reader as F-page J1820_DAYS_OR_COLOR). Stories, each a straight line in log beat fitted on the hard visits before MJD 58303 without the four: color; light; days; and the neighbors' own line in time (the visits just before and after).
Miss = beat seen over beat told. A story that is right misses by about its own scatter. Null: the same four misses for every set of four other visits left out together, 5,000 draws."""
import os,sys,csv,numpy as np; H=os.path.dirname(os.path.abspath(__file__))+'/'
FOUR=['1200120105','1200120107','1200120127','1200120131']
os.environ['SET']='_j1820'; sys.argv=['x','none']; C={'__file__':H+'climbs.py','__name__':'x'}; exec(compile(open(H+'climbs.py').read(),'climbs.py','exec'),C); G=C['P']['GR']; R=[]
for r in C['PK']:
    o=r['pointing']
    if o in C['META'] and float(r['l49'])>0: L,M=int(C['META'][o][0]),int(C['META'][o][1]); b,cl=C['beats'](G[L].bin(C['Z']['P_'+o]),M,L,1); R.append((float(r['mjd']),np.log10(float(r['l49'])),float(r['color']),b[0],b[1],M,o))
R=sorted(r for r in R if r[0]<58303); t,x,c,y,e=[np.array([r[i] for r in R]) for i in range(5)]; O=[r[6] for r in R]; n=len(R)
def told(q,story):
    k=~q
    if story=='neighbors in time': return np.interp(t[q],t[k],y[k])
    v={'color':c,'light':x,'days':t}[story]; w=1/(e[k]**2+.05**2); A=np.stack([np.ones(k.sum()),v[k]-v[k].mean()],1); b=np.linalg.solve(A.T@(A*w[:,None]),A.T@(w*y[k])); return b[0]+b[1]*(v[q]-v[k].mean())
f=np.array([o in FOUR for o in O]); print(__doc__); print(f'{n} hard visits, {f.sum()} of the four timed'); g=np.random.default_rng(1820); D=[np.isin(np.arange(n),g.choice(np.where(~f)[0],f.sum(),False)) for _ in range(5000)]
for i in np.where(f)[0]: print(f'  {O[i]} MJD {t[i]:.2f} light {10**x[i]:.2f} color {c[i]:.4f} beat {10**y[i]:.4f} (x/ {10**(1.96*e[i]):.2f}), {R[i][5]} pieces')
for s in('color','light','days','neighbors in time'):
    d=y[f]-told(f,s); rms=np.sqrt((d**2).mean()); N=np.array([np.sqrt(((y[q]-told(q,s))**2).mean()) for q in D]); print(f'{s:<18} seen over told: '+' '.join('x%.2f'%10**v for v in d)+f' | typical miss x{10**rms:.2f}; other fours, middle x{10**np.median(N):.2f}, worst 5 in 100 over x{10**np.percentile(N,95):.2f}')
q=(t<58303); print('all the hard visits: rank match of beat with color %.2f, with light %.2f, with days %.2f'%tuple(np.corrcoef(np.argsort(np.argsort(v)),np.argsort(np.argsort(y)))[0,1] for v in(c,x,t)))
