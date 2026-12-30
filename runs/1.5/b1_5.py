# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,io,contextlib; os.chdir('~/work/check_f/last_ride/ll88')
s=open('overlap.py').read().split("for p,t in ((5")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
import numpy as np,math,itertools
g=np.random.default_rng(5); XY=lambda q:(q%20,2*(q//20)) if q%20<16 else ((3 if (q//20)%2==0 else 1)+4*(q%20-16),2*(q//20)+1)
dist=lambda q,p:min(math.dist(XY(q),XY(l)) for l in LIT[p])
p=4
for hold,lab in((True,'held out'),(False,'every seat in')):
  for a,b in itertools.combinations(C,2):
    qs=[q for q in range(156) if (a,q,p) in RW and (b,q,p) in RW and not(hold and q in HELD[a]|HELD[b]) and any(B[i]==B[q] for i in LIT[p])]
    f=lambda c:np.array([abs(RW[c,q,p][0])>=1 and abs(RW[c,q,p][0])>3*RW[c,q,p][1] for q in qs]); x,y=f(a),f(b); d=np.array([dist(q,p) for q in qs]); obs=(x&y).sum()
    out=[]
    for nm,sh in(('three shells',np.digitize(d,[1.01,2.01])),('exact distance',np.unique(np.round(d,2),return_inverse=True)[1])):
        n=[]
        for _ in range(20000):
            z=y.copy()
            for s_ in np.unique(sh): k=np.where(sh==s_)[0]; z[k]=y[g.permutation(k)]
            n.append((x&z).sum())
        n=np.array(n); out.append(f'{nm}: chance {n.mean():.1f}, reaches it {np.mean(n>=obs):.4f}')
    print(lab,a,b,len(qs),'turned',x.sum(),y.sum(),'both',obs,'|',' | '.join(out),'| turned by shell',[(int((x[np.digitize(d,[1.01,2.01])==i]).sum()),int((np.digitize(d,[1.01,2.01])==i).sum())) for i in range(3)])
