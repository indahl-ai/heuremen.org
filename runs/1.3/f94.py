# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,math,numpy as np
exec(compile(open(os.path.expanduser('~/work/second check/turns/turns.py')).read().split('A={}\nfor day')[0],'turns.py','exec'))
NB=[1,2,3,16,20,21,23,36]
tot=[0,0]
for day,f,c in JOBS:
    A=turns(f,c,'C',1); B=turns(f,c,'C',10); T1,T10,xy=A[0],B[0],A[2]; lit10=B[1]; j=json.load(open(E+f+f'/job_ibm_{c}.json'))
    pairs=[(q,T1[q],T10[q]) for q in NB]
    print(f'\n{day} {c}: ten pulsed {lit10}; neighbors of q0 nearer another pulsed qubit or within 2 of one: '+(' '.join(f'q{q}(to q{r}, {math.dist(xy[q],xy[r]):.1f})' for q in NB for r in lit10 if r and math.dist(xy[q],xy[r])<=3.7) or 'none'))
    for q,a,b in pairs:
        d=b[0]-a[0]; e=math.hypot(a[1],b[1]); print(f'  q{q}: one {a[0]:+.2f}({a[1]:.2f}) ten {b[0]:+.2f}({b[1]:.2f}) change {d:+.2f} = {d/e:+.1f} errors'); tot[0]+=1; tot[1]+=abs(d/e)>2
    w=np.array([1/(a[1]**2+b[1]**2) for q,a,b in pairs]); d=np.array([b[0]-a[0] for q,a,b in pairs]); print(f'  pooled change {np.sum(w*d)/w.sum():+.2f} (+- {w.sum()**-.5:.2f}); sum of one {sum(a[0] for q,a,b in pairs):+.1f}, sum of ten {sum(b[0] for q,a,b in pairs):+.1f}')
    far=[q for q in T1 if math.dist(xy[q],xy[0])<=3.7 and q not in NB]; print('  other qubits within 3.7 of q0 not in the eight:',far)
print('\ncomparisons',tot[0],'beyond 2 errors',tot[1])
