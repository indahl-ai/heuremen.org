# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Findings 1.11 and 2.31, the turn a pulse from the early counts (turn_equation.py). Posted: a line through angles each folded into half a circle either way. Here: the one turn that fits every early count on the full circle. Same runs, same neighbors. 2 January 2027, after seeing the data."""
import sys,os,inspect,json,multiprocessing as mp,numpy as np
sys.dont_write_bytecode=True; H=os.path.expanduser('~/repo/checks/reads_seat/look_up_jumps'); os.chdir(H); sys.path.insert(0,H)
import full_empty as F
src=inspect.getsource(F.T.one); import re
NEW="(lambda G:G[sum(np.cos(np.radians(tn[n][:,None]-n*G[None])) for n in ea).argmax(1)])(np.arange(-180,180,.05) if 1 in ea else np.arange(-90,90,.05))"
def patch():
    m=re.search(r"np\.sum\(\[n\*tn\[n\] for n in ea\],0\)/sum\(n\*n for n in ea\)",src); assert m,src; s=src[:m.start()]+NEW+src[m.end():]; exec(compile(s,'patched','exec'),F.T.__dict__)
OLD=F.T.one
def both(r):
    a=F.lev(r); old=F.T.one; patch(); b=F.lev(r); F.T.one=old; return a,b
if __name__=='__main__':
    print(__doc__); rows=[(r['chip'],r['run']) for r in json.load(open('turn_equation_rows.json'))]
    with mp.Pool(6) as p: X=dict(zip(rows,p.map(both,rows,chunksize=4)))
    t=lambda x:x[4][0]['touching'][2] if x and x[4] and 'touching' in x[4][0] else None; U=[r for r in rows if X[r][0] and X[r][0][2]<.05 and t(X[r][0]) is not None]
    a=np.array([t(X[r][0]) for r in U]); b=np.array([t(X[r][1]) for r in U]); print('runs under 5 in 100 with a turn: %d | usual way, posted %d, full circle %d | the others, full circle: %s'%(len(U),(a<0).sum(),(b<0).sum(),[(*U[i],round(float(b[i]),2)) for i in np.where(b>=0)[0]])); print('middle turn of a run: posted %.2f, full circle %.2f | runs that move by over 1 degree: %s'%(np.median(a),np.median(b),[(*U[i],round(float(a[i]),2),round(float(b[i]),2)) for i in np.where(abs(a-b)>1)[0]]))
