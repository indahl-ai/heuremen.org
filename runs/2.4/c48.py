# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,sys,io,contextlib,numpy as np
src=open(os.path.expanduser('~/work/clock/last_ride/s6/clock8.py')).read().split("print('### 5.4')")[0]; exec(src)
R=H+'the_show/runs/2026-10-31-darkwave-clock/'; k=[(a,s,N) for N in(4,8) for s in 'XY' for a in 'DM']
for c in('ibm_kingston','ibm_marrakesh'):
    J=[]
    for d in sorted(glob.glob(R+'day_*_'+c)):
        S=json.load(open(d+'/job_clock.json'))['S']; C=np.load(d+'/raw_C.npz'); m=len(S)
        J.append((os.path.basename(d).split('_')[1],np.array(S),{N:arrow([C[f'fin_{k.index(("M","X",N))}']],[C[f'fin_{k.index(("M","Y",N))}']],m)/arrow([C[f'fin_{k.index(("D","X",N))}']],[C[f'fin_{k.index(("D","Y",N))}']],m) for N in(4,8)}))
    for lab,drop in(('everyone in',set()),('held out',HELD[c]|({111,119} if 'marr' in c else set()))):
        r={N:np.array([np.median(v[N][~np.isin(S,list(drop))]) for _,S,v in J]) for N in(4,8)}; n=(~np.isin(J[0][1],list(drop))).sum()
        i=g.integers(0,len(J),(5000,len(J))); dif=r[4]-r[8]
        print(c,'|',lab,'| neighbors',n,'| runs',len(J),'| '+' | '.join('after %d kept %.4f [%.4f, %.4f], cost %.1f%%'%(N,np.median(r[N]),*np.percentile(np.median(r[N][i],axis=1),[2.5,97.5]),100-100*np.median(r[N])) for N in(4,8)),'| eight lost more than four on %d runs, middle extra %.2f%% [%.2f, %.2f]'%((dif>0).sum(),100*np.median(dif),*np.percentile(100*np.median(dif[i],axis=1),[2.5,97.5])))
