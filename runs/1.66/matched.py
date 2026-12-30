# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import os,numpy as np
D=os.path.expanduser('~/work/seat/q47/data/run%d_final.npz')
P=(('K9','D09'),('S19','D19'),('SH9','DH9')); A={}
for r in (1191,1192,1193):
    z=np.load(D%r); q=list(range(156)); last=lambda k: z[k.replace('|','_')].astype(complex)
    c0=last('F0').mean(0); d=last('F1').mean(0)-c0
    def p(k): x=((last(k)-c0)*np.conj(d)).real/abs(d)**2; return x.mean(0),x.std(0)/len(x)**.5
    up=(p('T0|X')[0]>.75)&(p('T0|Y')[0]>.75); A[r]=(up,{(a,h):(p(f'{a}|{h}')[0]-p(f'{b}|{h}')[0],np.hypot(p(f'{a}|{h}')[1],p(f'{b}|{h}')[1])) for a,b in P for h in 'XY'},q)
up=A[1191][0]&A[1192][0]&A[1193][0]; q=np.array(A[1191][2]); n=np.where(up)[0]
G=np.array([[A[r][1][k][0][i] for r in A for k in A[r][1]] for i in n]); E=np.array([[A[r][1][k][1][i] for r in A for k in A[r][1]] for i in n])
o=np.argsort(-G.mean(1)); print(len(n),'qubits up on both hands in all three jobs,',G.shape[1],'comparisons each')
for j in list(o[:5])+[list(q[n]).index(145)]+list(o[-3:]): print('  q%d %+.1f points, error %.1f, %d of 18 kept | by job'%(q[n[j]],100*G[j].mean(),100*np.sqrt((E[j]**2).sum())/18,(G[j]>0).sum()),' '.join('%+.1f'%(100*G[j,6*s:6*s+6].mean()) for s in range(3)))
print('  more left / less left:',int((G.mean(1)>0).sum()),int((G.mean(1)<0).sum()),'| spread of the others %.2f points'%(100*G.mean(1)[o[1:]].std()))
