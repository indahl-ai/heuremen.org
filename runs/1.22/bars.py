"""H-9, second layout, every seat in: the same count at several bars for 'turned'. Reads next_door.py's own turns and errors."""
import sys,io,contextlib,re,os
sys.argv=['next_door.py','all']; src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'next_door.py')).read()
a="h=abs(t[k])>max(10,3*e[k])"; assert src.count(a)==1
src=src.replace(a,"R_.append((int(W[q,l[0]]),float(t[k]),float(e[k]))); "+a); g={'R_':[],'__file__':os.path.abspath(__file__),'__name__':'x'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src,'next_door.py','exec'),g)
R=g['R_']; print('readings',len(R))
for d in (0,5,10,15,20,30):
    f=lambda c:(sum(abs(t)>max(d,3*e) for w,t,e in R if c(w)),sum(1 for w,t,e in R if c(w)))
    print('past 3 errors and %2d degrees: next door %d of %d | farther %d of %d'%(d,*f(lambda w:w==1),*f(lambda w:w>1)))
