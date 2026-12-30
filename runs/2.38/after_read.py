# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""S74, after the read: is JUNO's +0.00 a real number? Are the counts whole and as scattered as real counts are; where does the best start sit on a finer grid; and do one step's removals move it at all?
REPRODUCE: cd ~/work/second check/s74; ~/repo/qvenv/bin/python -I -W ignore after_read.py"""
import os,sys; D=os.path.expanduser('~/work/second check/s74/'); sys.argv=['x','none']; G={'__file__':D+'start_read.py','__name__':'x'}; exec(compile(open(D+'start_read.py').read(),'r','exec'),G); np=G['np']; print(__doc__)
n=np.array(G['J']['I'].nobs,float); bg=G['J']['BG'].sum(0); print('JUNO: %d steps, %d counts, all whole numbers: %s, first ten %s'%(len(n),n.sum(),bool((n==n.round()).all()),n[:10].astype(int)))
fine=np.round(np.arange(-.3,.301,.005),4); G['S']=fine; R=G['RN']; quad,dstep,low=G['quad'],G['dstep'],G['low']
def run(L,JS): w=L@(n-bg); c=quad(JS,w,n)+R.pj[None,None,:,None]; m,x,e=low(dstep(dstep(c,2),1),G['MS'][::2],0); i=m.argmin(); d=m-m.min(); k=np.flatnonzero(d<=3.84); b=np.flatnonzero(d<=4.79); return fine[i],m.min(),fine[k[0]],fine[k[-1]],fine[b[0]],fine[b[-1]],d[np.abs(fine).argmin()],x[i]
r=run(R.L,R.JS); print('JUNO slow beat, steps of .005: best start %+.3f, range at 3.84 %+.3f to %+.3f, at its own bar 4.79 %+.3f to %+.3f, zero worse by %.3f, size %.4g; misfit %.1f over %d steps'%(r[0],*r[2:7],r[7],r[1],len(n)))
V0=np.linalg.inv(R.L.T@R.L); T=np.linalg.inv(R.L); o=[]
for q in range(len(n)): V=V0.copy(); V[q,q]+=1e9; L=np.linalg.cholesky(np.linalg.inv(V)).T; o.append(run(L,R.JS@(L@T).T)[0])
o=np.array(o); k=np.argsort(abs(o-r[0]))[::-1][:5]; E=G['J']['I'].bin_edges; print('one step left out: best start runs %+.3f to %+.3f; the five that move it most: %s'%(o.min(),o.max(),', '.join('%.2f MeV %+.3f'%(E[i:i+2].mean(),o[i]) for i in k)))
