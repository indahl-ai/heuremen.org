# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
from scipy.stats import spearmanr
f=dict(D1=6769,D2=6979,D3=6880,D4=7120,D5=7180,D6=7032,D7=6910,D8=7075,D9=6868,X1=7372,X2=7554,X3=7258,X4=7461,Z1=7316,Z2=7502,Z3=7200,Z4=7412)
D=[f'D{i}' for i in range(1,10)];X=['X1','X2','X3','X4'];Z=['Z1','Z2','Z3','Z4']
turn={'Z1':'.5 .1 2 .1 .2 .4 .1 .6 .1 .4 .3 .2 .3','Z2':'.3 .5 .2 .2 .5 .2 .3 1.1 .4 .3 .1 .1 .3','Z3':'.3 .4 .3 .2 .4 .4 .3 .3 1.8 4.2 .3 .1 .4','Z4':'.5 .5 .3 .2 .2 .3 1.3 .2 .2 .3 .3 .3 .3',
'X1':'2.7 .4 .3 .3 .1 .3 .2 .4 .5 .1 .2 .3 .4','X2':'.4 13.4 .2 .1 .3 .6 .3 .3 .3 .3 .4 .3 .3','X3':'.1 .3 .5 .4 .3 .3 .4 .4 1.3 .2 .4 2.1 .2','X4':'.2 .2 .2 .2 .3 .2 .4 .2 .5 .2 .3 .4 .3'}
flip={'Z1':'0 0 .6 0 0 0 .1 0 0 0 0 0 0','Z2':'0 .2 0 .1 0 0 .1 .1 0 0 0 0 0','Z3':'0 .1 .1 .1 .1 .1 .1 0 .2 .1 0 .1 .1','Z4':'0 0 0 0 .1 0 1.2 0 0 0 0 0 .1',
'X1':'1.9 0 0 0 0 0 .1 0 0 0 0 0 .1','X2':'.1 2.3 0 0 .2 .2 0 .2 .1 0 0 0 0','X3':'0 0 .1 0 0 0 0 0 .1 0 0 .1 .1','X4':'0 0 0 0 .1 0 0 0 0 0 0 0 0'}
wired=dict(Z1='14',Z2='4578',Z3='2356',Z4='69',X1='23',X2='1245',X3='5689',X4='78')
R=[]
for r in turn:
    cols=(X if r[0]=='Z' else Z)+D; a=turn[r].split(); b=flip[r].split(); assert len(a)==len(b)==13
    for c,t,p in zip(cols,a,b): R.append((abs(f[r]-f[c]),float(t),float(p),c[0]=='D' and c[1] in wired[r],r,c))
g=np.array([x[0] for x in R]);t=np.array([x[1] for x in R]);w=np.array([x[3] for x in R])
print(len(R),'mean',t.mean().round(2),'median',np.median(t),'(page: .6, .3, nine at 1 or more)')
print('pairs at 1 degree or more, by gap:')
for x in sorted(R):
    if x[1]>=1 or x[2]>=.5: print(f'  {x[4]} read, {x[5]}: gap {x[0]} MHz, turn {x[1]}, flip {x[2]}%, {"wired" if x[3] else "not wired"}')
for lo,hi in((0,100),(100,200),(200,400),(400,900)):
    m=(g>=lo)&(g<hi);print(f'gap {lo}-{hi}: n {m.sum()}, median {np.median(t[m]):.2f}, mean {t[m].mean():.2f}, at 1 or more {(t[m]>=1).sum()}')
for k,m in(('wired',w),('not wired',~w)): print(k,m.sum(),'median',np.median(t[m]),'at 1 or more',(t[m]>=1).sum())
print('rank link gap-turn',spearmanr(g,t).statistic.round(3)); rng=np.random.default_rng(1)
s=[spearmanr(g,rng.permutation(t)).statistic for _ in range(5000)];print('shuffles at least as far below 0:',np.mean(np.array(s)<=spearmanr(g,t).statistic))
m=(g>=200);print('far pairs named, largest first:',[(x[4],x[5],x[0],x[1]) for x in sorted(R,key=lambda x:-x[1]) if x[0]>=200][:6])
