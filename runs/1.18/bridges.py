# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""1.18's 12 qubits that sit between patches, read alone, every row in. Loud = 3 degrees a pulse or more and past three errors, as in own87.py. Defined after the data."""
import os,sys,collections; os.environ['HELD']='0'; sys.argv=['x']; sys.path.insert(0,os.path.expanduser('~/work/check_c/last_ride/logic/ll87')); import own87 as O
R,nb=O.rows(); B=O.cut(nb=nb); X=[x for x in R if B[x[2]] is None]; print(__doc__); print(len(X),'rows,',sum(map(O.loud,X)),'loud')
for lab,f in(('wired to a pulsed qubit',lambda x:bool(nb[x[2]]&set(x[6]))),('not wired to one, a pulsed qubit in a patch it is wired to',lambda x:not nb[x[2]]&set(x[6]) and bool({B[m] for m in nb[x[2]]}&{B[m] for m in x[6]}-{None})),('no pulsed qubit in either patch',lambda x:not nb[x[2]]&set(x[6]) and not({B[m] for m in nb[x[2]]}&{B[m] for m in x[6]}-{None}))):
    v=[x for x in X if f(x)]; print('  %s: %d of %d loud |'%(lab,sum(map(O.loud,v)),len(v)),', '.join('%s %s q%d %+.1f (%.1f)'%(x[0],x[1],x[2],x[3],x[4]) for x in v if O.loud(x)))
