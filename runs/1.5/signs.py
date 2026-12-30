# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import io,contextlib,sys,itertools
sys.path.insert(0,'~/work/check_f/logic'); from held import HELD
with contextlib.redirect_stdout(io.StringIO()): exec(open('~/work/seat/field/patch.py').read().split("def cut(")[0])
from math import comb
for p,t in ((5,'q0 alone'),(4,'ten lit')):
    print(t)
    for keep in ('held out','held in'):
        ok=lambda c,q:keep=='held in' or q not in HELD[c]
        for a,b in itertools.combinations(C,2):
            qs=[q for q in range(156) if (a,q,p) in RW and (b,q,p) in RW and ok(a,q) and ok(b,q) and min(abs(RW[a,q,p][0]),abs(RW[b,q,p][0]))>=1]
            s=[q for q in qs if RW[a,q,p][0]*RW[b,q,p][0]>0]; cl=[q for q in qs if all(abs(RW[c,q,p][0])>3*RW[c,q,p][1] for c in (a,b))]; sc=[q for q in cl if q in s]
            def neg(c): v=[RW[c,q,p][0] for q in range(156) if (c,q,p) in RW and ok(c,q) and abs(RW[c,q,p][0])>=1]; return np.mean(np.array(v)<0),len(v)
            fa,na=neg(a); fb,nb_=neg(b); pr=fa*fb+(1-fa)*(1-fb); n=len(qs); P_=sum(comb(n,k)*pr**k*(1-pr)**(n-k) for k in range(len(s),n+1))
            print('  %s %s~%s: same sign %d of %d, luck gives %.2f each, P %.3f | past 3 errors on both: %d of %d %s'%(keep,a,b,len(s),n,pr,P_,len(sc),len(cl),'' if len(cl)>9 else ' '.join('q%d(%+.1f %+.1f)'%(q,RW[a,q,p][0],RW[b,q,p][0]) for q in cl)))
    for c in C:
        v=[(q,)+RW[c,q,p] for q in range(156) if (c,q,p) in RW and q not in HELD[c]]; pl=[(q,round(float(x),1),round(float(e),1)) for q,x,e in v if x>=1]; print('  %s: %d read, minus past 3 errors %d, plus past 3 errors %d, all plus of 1 or more: %s'%(c,len(v),sum(x<-3*e and x<=-1 for q,x,e in v),sum(x>3*e and x>=1 for q,x,e in v),pl))
