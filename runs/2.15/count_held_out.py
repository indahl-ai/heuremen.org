# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,io,contextlib,numpy as np
D=os.path.expanduser('~/repo/arxiv_one_readout/deciding_runs'); sys.path.insert(0,D); g=np.random.default_rng(3)
with contextlib.redirect_stdout(io.StringIO()): import analyze as a
for chip in ('ibm_fez','ibm_kingston','ibm_marrakesh'):
    with contextlib.redirect_stdout(io.StringIO()): J=a.Job('count',chip,D,None)
    S=J.info['S']; out={84,86,144}|({13,15,111,113,115,119} if 'marrakesh' in chip else set()); k=np.array([q not in out for q in S]); sh=J.rec['shots']
    co=lambda md:np.hypot(J.mean_pm((0,1),'fin',len(S),mode=md,N=81,setting='YY'),J.mean_pm((0,1),'fin',len(S),mode=md,N=81,setting='XX'))
    d,m=co('D'),co('M'); fl=.05
    for nm,ok in (('as filed, all seats',np.full(len(S),True)),('shut seats out',k)):
        for lab,u in (('readable waits',ok&(d>=fl)),('every seat',ok)):
            r=m[u]/d[u]; b=np.percentile([np.median(g.choice(r,len(r))) for _ in range(4000)],[2.5,97.5]); print('%-14s %-20s %-15s seats %3d | kept after 81 / wait %.3f [%.3f, %.3f]'%(chip,nm,lab,u.sum(),np.median(r),*b))
