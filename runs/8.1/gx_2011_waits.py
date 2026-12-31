# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, late_only as LO
from multiprocessing import get_context
K="GX 339-4 2010/11 radio 3.33 cm"; WT=(4.5,7.43,7.8,8.0,8.7,10.8,12.3); q=lambda v:tuple(np.percentile(v,[50,2.5,97.5]))
if __name__=='__main__':
    F=sys.argv[1]; N=400; off=0; LO.load(F); D=LO.D
    M,n,b=D.HOLD[K][:3]; a0=M['LEG'][n]['down'][0]; r=D.run(K,0,1,0)
    print('RADIO VISITS: days after the X-ray flicker came back (MJD %.1f, known only to %.1f to %.1f), and the radio as a share of its way-up level'%((a0,)+tuple(M['T0'][n]))); [print('  %.2f  %.2f'%(t,o)) for t,o in zip(r['rt'],r['over']) if 0<t<40]
    print('REAL with the wait taken out. A = X-rays moved, gap counted from the same start. B = the start moves too')
    for w in (0,)+WT:
        for s,l in ((0,'A'),(1,'B')): r=D.run(K,w,s,0); print('  out %5.2f %s missing %.2f [%.2f, %.2f] | extra %.2f [%.2f, %.2f] | dark %.2f [%.2f, %.2f] d'%(w,l,*q(r['dark']),*q(r['back']),*q(r['days'])),flush=True)
    with get_context('fork').Pool(6,LO.load,(F,)) as P:
        for lag in (0,)+WT:
            r=D.run(K,lag,1,0); a,b=np.median(r['dark']),np.median(r['days'])
            for t in (WT if lag==0 else (lag,)):
                W=np.array(P.map(LO.world,[(K,lag,t,i+off) for i in range(N)],10)); m,dd=W[:,0],W[:,3]
                print('OUT %5.2f TRUE %5.2f | missing real %.2f made-up %.2f (%.2f to %.2f) reach %d | dark real %.2f made-up %.2f (%.2f to %.2f) reach %d | both %d of %d | dark exactly 0: %d'%(lag,t,a,*q(m),(m>=a).sum(),b,*q(dd),(dd>=b).sum(),((m>=a)&(dd>=b)).sum(),N,(dd==0).sum()),flush=True)
