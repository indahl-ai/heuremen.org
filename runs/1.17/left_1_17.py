# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os; sys.path.insert(0,os.path.expanduser('~/repo/papers/findings/section1_second_read'))
from second_reader import *
from fractions import Fraction
import allcounts as ac
for run,c in (('control_run','fez'),('control_run','kingston'),('control_run','marrakesh'),('dose_repeat','fez')):
    S,E,r=control(c,39,run); _,K,s=control(c,10,run); one,e1=turn(r,8); ten,et=turn(s,8); D={N:turn(r,N) for N in (2,4,8)}; k,m,ek,h=ac.fit(D); print('\n%s %s, pulse counts in the ten-pulsed arm: eight'%(c,run))
    for nm in ('none within 4 sites','more than two thirds','exactly two thirds'):
        T=[]
        for i,q in enumerate(S):
            n=[x for x in E if sites(q,x)<2.01]; f=Fraction(len([x for x in n if x in K]),len(n)) if n else None
            if not {'none within 4 sites':not any(sites(q,x)<4.01 for x in K),'more than two thirds':f is not None and f>Fraction(2,3),'exactly two thirds':f==Fraction(2,3)}[nm]: continue
            T.append((q,8*k[i],one[i],ten[i],max(e1[i],et[i])))
        for lab,keep in (('as filed, eight alone past 6',[x for x in T if abs(x[2])>6]),('circles back, past 6',[x for x in T if abs(x[1])>6])):
            out=[]
            for x in keep:
                t=x[1] if lab[0]=='c' else x[2]; u=x[3]; sg=np.sign(t); out.append((abs(t),sg*(u+360*round((t-u)/360)),sg*u,x[4]))
            if not out: print('  %s, %s: none'%(nm,lab)); continue
            o=np.array(out); b=o[:,3]<12; g=lambda j,w:o[w,j].sum()/o[w,0].sum() if w.any() else float('nan'); print('  %-22s %-29s n %2d, nearest full %.2f, nearest none %.2f | faint out n %2d, %.2f, %.2f'%(nm,lab,len(o),g(1,b|True),g(2,b|True),b.sum(),g(1,b),g(2,b)))
        ch=[x for x in T if (abs(x[1])>6)!=(abs(x[2])>6) or abs(x[1]-x[2])>60]; print('     changed:',', '.join('q%d full %.0f (eight alone %.0f), ten %.0f'%x[:4] for x in ch) or 'none')
