# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""1.24, the outside audit's typical error, from our raw files, all 351 in: root mean square of the next day's eight-pulse turn less eight times the first day's, and with no turn called."""
import os,sys,io,contextlib,numpy as np
H=os.path.expanduser('~/'); p=H+'work/check_m/last_ride/h03/turns.py'; s=open(p).read(); line=[x for x in s.split('\n') if x.startswith('LEFT=')][0]
s=s.replace(line,"LEFT={c:set() for c in ('fez','kingston','marrakesh')}").replace("    for a,b_ in x.items(): tot","    globals().setdefault('ROW',{})[c]=(np.array(S),k.copy(),t.copy(),d.copy(),e.copy())\n    for a,b_ in x.items(): tot")
g={'__name__':'x','__file__':p}; sys.argv=[p,'held']
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s,p,'exec'),g)
R=g['ROW']; D=np.concatenate([r[3] for r in R.values()]); T=np.concatenate([(r[2]+180)%360-180 for r in R.values()]); rms=lambda x:np.sqrt((x**2).mean()); print(__doc__)
print('neighbors %d | our numbers %.1f degrees | pulse did nothing %.1f degrees | middle miss %.1f'%(len(D),rms(D),rms(T),np.median(abs(D))))
for c,r in R.items(): i=np.argsort(-abs(r[3]))[:4]; print('  ',c,'our numbers %.1f, nothing %.1f'%(rms(r[3]),rms((r[2]+180)%360-180)),'| largest misses',[('q%d'%r[0][j],round(float(r[3][j]),0),'error %.0f'%r[4][j]) for j in i])
