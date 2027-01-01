# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,collections
import numpy as np
P=os.path.expanduser('~/repo/checks/reads_seat/peg_crawl.py'); s=open(P).read(); exec(s[:s.index('rho=')])
pc=lambda g:100*(np.exp(np.median(g))-1)
print('percent our lifetime sits from IBM\'s (jobs)\n%-11s %16s %16s %8s   updates followed past a day: ours lower after the first day, middle change'%('chip','under a day','a day or older','change'))
L=N=0
for c,v in sorted(rows.items()):
    y=[x[2] for x in v if x[0]<24]; o=[x[2] for x in v if x[0]>=24]; d=collections.defaultdict(lambda:([],[]))
    for x in v: d[x[1]][x[0]>=24].append(x[2])
    b=[pc(n)-pc(f) for f,n in d.values() if f and n]; L+=sum(z<0 for z in b); N+=len(b); big=max(len(n) for f,n in d.values())
    print('%-11s %8.1f (%3d) %8.1f (%3d) %8.1f   %d of %d, %.1f | %d of the %d older jobs share one update'%(c,pc(y),len(y),pc(o),len(o),pc(o)-pc(y),sum(z<0 for z in b),len(b),np.median(b),big,len(o)))
print('all eight: lower on %d of %d updates; jobs %d'%(L,N,sum(map(len,rows.values()))))
