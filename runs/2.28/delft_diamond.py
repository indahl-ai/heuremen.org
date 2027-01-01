# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys
T={}
for l in open(sys.argv[1]):
    f=l.split()
    if l[0]!='#' and f: T.setdefault(int(f[1]),{})[f[0]]=(float(f[2])**2+float(f[3])**2)**.5
print('arXiv:2505.05582, page 4, figure 2b: how much of the timing is left')
print('rounds  all together  bright  dark  average of the two sorted')
for n,t in sorted(T.items()): print('%5d %11.2f %9.2f %6.2f %9.2f'%(n,t['mean'],t['bright'],t['dark'],(t['bright']+t['dark'])/2))
