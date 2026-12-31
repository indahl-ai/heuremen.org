# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""XTE J1118+480 after 15 June 2000: is there a faint beat at some other speed?
Uses ruler one of late_beat.py, in this folder, on late_beat_points.txt, at 23 speeds instead of one.
Usage: python3 faint_beat.py   (needs numpy and scipy; about a second)
Defined after the data were seen. Size is in thousandths of the light squared, with one standard error."""
import os,io,contextlib,numpy as np
D=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(D,'late_beat.py')).read(); print(__doc__)
R=[]
for b in np.geomspace(.045,.2,23):
    g={'__file__':os.path.join(D,'late_beat.py'),'__name__':'x'}
    with contextlib.redirect_stdout(io.StringIO()): exec(src.replace('BEAT=.19;','BEAT=%.5f;'%b),g)
    q=np.array(g['R'][1:]); w=1/q[:,1]**2; a=(w*q[:,0]).sum()/w.sum(); e=w.sum()**-.5; R.append((b,a,e,(q[:,0]>0).sum(),len(q)))
    print('  beat %.3f: the %d later visits together %5.1f (%.1f), %4.1f times its error; above zero in %d of %d'%(b,len(q),a,e,a/e,(q[:,0]>0).sum(),len(q)))
m=max(R,key=lambda r:r[1]/r[2]); print('  Strongest near %.3f, at %.1f times its error, the best of %d speeds tried. No single visit shows it well.'%(m[0],m[1]/m[2],len(R)))
