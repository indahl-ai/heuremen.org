# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import glob
from second_reader import *
H=os.path.expanduser('~/repo/darkwave_daily/'); med=np.median
for c in ('marrakesh','kingston'):
    K=[]; D=[]
    for p in sorted(glob.glob(H+'day_*_ibm_%s'%c)):
        if not os.path.exists(p+'/raw.npz'): continue
        S=json.load(open(p+'/job_daily_table.json'))['S']; z=np.load(p+'/raw.npz'); v={k:1-2*bits(z[k],len(S)).mean(0) for k in z.files}; s=lambda m:np.hypot(v['4|%s|X'%m],v['4|%s|Y'%m]); K.append(s('M')/s('D')); D.append(os.path.basename(p))
    K=np.array(K)[:24]; D=D[:24]; m=med(K,0); q=lambda i:'q%d'%S[i]; print('%s: %d days, %s to %s. The middle neighbor kept %.2f of what the wait left'%(c,len(K),D[0],D[-1],med(m)))
    if c=='marrakesh':
        for n in (96,136,88,113): x=K[:,S.index(n)]; print('  q%d: middle day %.3f, lowest %.2f, highest %.2f, kept less than the wait on %d of %d days. Odd days %.2f, even days %.2f'%(n,med(x),x.min(),x.max(),(x<1).sum(),len(x),med(x[0::2]),med(x[1::2])))
    a=[i for i in range(len(S)) if (K[:,i]<1).all()]; b=[i for i in range(len(S)) if (K[:,i]>1).all()]; print('  kept less than the wait on every day: %d of %d. %s'%(len(a),len(S),', '.join('%s %.2f'%(q(i),m[i]) for i in sorted(a,key=lambda i:m[i])))); print('  kept more than the wait on every day: %d. %s'%(len(b),', '.join('%s %.2f'%(q(i),m[i]) for i in b) or 'none'))
