# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys
print('arXiv:2503.14424, table I, page 14')
S={'end pair (1,2) over inner (3,4)':((0,1),(2,3)),'top (1,3) over bottom (2,4)':((0,2),(1,3)),'(1,4) over (2,3)':((0,3),(1,2))}
R=[[float(v) for v in l.split()] for l in open(sys.argv[1]) if l[0]!='#']
for k,(a,b) in S.items():
    for n,o in (('energy life',1),('quality',5)):
        print('%-34s %-11s'%(k,n),*['chip %d: %.2f'%(r[0],sum(r[o+i] for i in a)/sum(r[o+i] for i in b)) for r in R])
