# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys
sys.path.insert(0,'~/work/check_l/light3/iron')
from refit import *
Z=list(range(106,118)); LIT=[100,101,118,119,130,131,146,147,148,149]; Q=[102,103,104,105,120,121,122,123,125,126,127,128]
dat={n:load(n) for n in Z+LIT+Q}; B={n:fit(dat[n]) for n in dat}
rg=lambda v:'%.2f to %.2f, middle %.2f'%(min(v),max(v),np.median(v))
print('Bite place held at | 12 zeros raw | 12 quiet nights either side | 10 clearly lit | misfit zeros / quiet / lit')
for E in (None,8.4,8.6,8.8,9.0,9.2,9.4):
    b={n:(B[n] if E is None else fit(dat[n],Ec=E,start=B[n]['start'])) for n in dat}
    print('loose' if E is None else E,'|',' | '.join(rg([b[n]['N'] for n in s]) for s in (Z,Q,LIT)),'|',' / '.join('%.0f'%sum(b[n]['chi'] for n in s) for s in (Z,Q,LIT)),'| 105 to 106: %.2f to %.2f; 117 to 118: %.2f to %.2f'%tuple(b[n]['N'] for n in (105,106,117,118)))
print('\nForce NO line: misfit added, bite loose | place held at 9.03 (4 = 2 errors, 9 = 3)')
for w,s in (('ZERO',Z),('QUIET',Q),('LIT',LIT)):
    for n in s:
        h=fit(dat[n],Ec=9.03,start=B[n]['start']); print(w,n,'+%.0f'%(fit(dat[n],N=0.,start=B[n]['start'])['chi']-B[n]['chi']),'| +%.0f'%(fit(dat[n],Ec=9.03,N=0.,start=B[n]['start'])['chi']-h['chi']),'| place loose beats held by %.0f'%(h['chi']-B[n]['chi']),'| share held %.0f eV'%h['ew'])
print('\nPaper raw against mine loose, nights the paper prints above .5: ratio');
import re
for l in open(H+'nights_out.txt'):
    m=re.match(r'(\d+) \| ([\d.]+) \| ([\d.]+) \|',l)
    if m and int(m[1]) in dat and float(m[3])>.5: print(m[1],'%.1f'%(B[int(m[1])]['N']/float(m[3])),end='  ')
print('\nA 1 percent bump as wide as the line is worth %.0f eV'%(.01*S*np.sqrt(2*np.pi)*1000))
