# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os
sys.path.insert(0,os.environ.get('LIB',os.path.expanduser('~/repo/papers/findings/recount_1.59/reviewer')))
import recount_1_59 as R
A=[r for c in ('kingston','pittsburgh','fez','aachen') for r in R.collect(c)]
no47=lambda S:[r for r in S if (r['chip'],r['q'])!=('kingston',47)]
W=[r for r in A if r['dist']==1]
for sd in (7,11):
    for n,s in (('all',A),('all but kingston q47',no47(A)),('wired',W),('wired but kingston q47',no47(W)),('wired, kingston q47 out, kingston',[r for r in no47(W) if r['chip']=='kingston']),('wired, pittsburgh',[r for r in W if r['chip']=='pittsburgh'])): print('seed',sd,n,R.f(R.est(s,'matched',seed=sd)))
for k in (1,2,3,4,6,9): print(k,'readouts, wired but q47',R.f(R.est([r for r in no47(W) if r['k']==k],'matched')))
print('wired but q47, one readout taken 2% longer than stated',R.f(R.est(no47(W),'matched',1.02)))
print('not wired',R.f(R.est([r for r in A if r['dist']>1],'matched')))
