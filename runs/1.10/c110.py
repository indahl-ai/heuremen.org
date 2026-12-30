# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,io,contextlib,numpy as np
s=open(os.path.expanduser('~/work/second check/turn_loss/audit.py')).read(); i=s.index("print('== 1.10"); g={'__name__':'x','__file__':os.path.expanduser('~/work/second check/turn_loss/audit.py')}
with contextlib.redirect_stdout(io.StringIO()): exec(s[:i],g)
cap={'fez':1.5,'kingston':1.3,'marrakesh':2.0}; H={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{13,15,84,86,113,115,144}}
for c in cap:
    r=g['ROW'][c]; S=np.array(r['S']); k=r['k']; o=np.array([q in H[c] for q in S]); b=abs(k)>cap[c]; print('1.10',c,'everyone %d of %d | left out %d of %d | limit %.1f |'%(b.sum(),len(S),b[~o].sum(),(~o).sum(),cap[c]),', '.join('q%d %+.2f %s'%(q,x,'over' if abs(x)>cap[c] else 'under') for q,x in zip(S[o],k[o])),'| biggest q%d %.1f'%(S[abs(k).argmax()],abs(k).max()))
