# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,io,sys,contextlib
P=os.path.expanduser('~/work/check_m/last_ride/h03/turns.py'); s=open(P).read()
o='ek=1/np.sqrt(sum(N*N*W[N] for N in r))'; assert s.count(o)==1
for nm,n in (('as posted',o),('4 in the weights only, plain counting error carried through',"ek=np.sqrt(sum((N*W[N]*er(Z,V,N))**2 for N in r))/sum(N*N*W[N] for N in r)")):
    g={'__name__':'x','__file__':P}; sys.argv=[P,'all']
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s.replace(o,n),P,'exec'),g)
    print(nm,g['tot'])
