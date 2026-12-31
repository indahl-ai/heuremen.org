# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,io,contextlib
P=os.path.expanduser('~/work/check_m/last_ride/h03/turns.py'); s=open(P).read(); sys.argv=[P,'all']
for f in ('4','1','0'):
    b=io.StringIO()
    with contextlib.redirect_stdout(b): exec(compile(s.replace('**2+4)','**2+%s)'%f),P,'exec'),{'__name__':'x','__file__':P})
    print('floor %s deg^2:'%f,b.getvalue().strip().split('\n')[-1])
