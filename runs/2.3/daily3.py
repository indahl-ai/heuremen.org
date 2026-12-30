# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,glob,os
exec(open('~/work/clock/last_ride/s6/clock8.py').read().split("print('### 5.4')")[0])
for c in('ibm_kingston','ibm_marrakesh'):
    for lab,drop in(('every seat in',set()),('13 held out',HELD[c])):
        s=[];r=[]
        for d in sorted(glob.glob(H+f'darkwave_daily/day_2026*_{c}')):
            if not '20261102'<=os.path.basename(d).split('_')[1]<='20261202': continue
            z=np.load(d+'/raw.npz'); S=json.load(open(d+'/job_daily_table.json'))['S']; k=np.array([q not in drop for q in S])
            A={(a,N):arrow([z[f'{N}|{a}|X']],[z[f'{N}|{a}|Y']],len(S))[k] for a in 'DM' for N in(1,4)}; s.append(share(A['D',1],A['M',1],A['D',4],A['M',4])); r.append(med(A['M',4]/A['D',4]))
        s=np.array(s); r=np.array(r); print(c,lab,len(s),'days | by name',ci(s[:,0]),'| middle losses',ci(s[:,1]),'| middle neighbor',ci(s[:,2]),'| kept',ci(r),'%.3f to %.3f'%(r.min(),r.max()))
