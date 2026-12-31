# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""8.20: slide the radio along the gamma light BY THE CLOCK, and keep only hours where both were watched. Uses the dots and the radio exactly as v404_slide.py reads them. That script slid by rows and wrapped the ends round, so it never tested a slide in days. Defined after the data."""
import numpy as np,io,contextlib,os
DOC=__doc__
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'v404_slide.py'),encoding='utf8').read().split('\nprint(__doc__)')[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
D=[-6,-5,-4,-3,-2.5,-2,-1.5,-1,-.75,-.5,-.25,0,.25,.5,.75,1,1.5,2,2.5,3,4,5,6]
print(DOC); print('Each cell: match (dots with radio). Minus: the radio is taken that many days EARLIER than the gamma dot.')
for nm,m in (('17.6 GHz',blue),('5.1 GHz',orange),('either',blue|orange)):
    for h in (.125,.25):
        for how in ('mean','median'):
            o=[]
            for d in D:
                z=np.array([(g[1],radio(m,g[0]+d,h,how)) for g in G]); z=z[np.isfinite(z[:,1])]; o.append('%+.2f: %s'%(d,'%+.2f (%d)'%(spearmanr(z[:,0],z[:,1])[0],len(z)) if len(z)>7 else 'under 8 dots'))
            print('%s, within %d h, %s\n   %s'%(nm,h*24,how,' | '.join(o)))
