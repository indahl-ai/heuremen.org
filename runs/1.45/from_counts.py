# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""The barrier result worked out again from the saved counts, with no Amazon login. 96 programs, 500 shots each, Rigetti Cepheus, 22 December 2026 (UTC).
Needs numpy. Argument 1: bar21.py. Argument 2: barrier_counts.json.
It takes the scoring code out of bar21.py as it is, and runs that on the counts. Nothing else in bar21.py is run.
Arms: nobar = no barrier, bar = barrier. A = the spectator qubits are not read, E = they are read too. Depth = layers of gates.
In the counts file, success = shots where both qubits came out as they should, and ones = how often each measured qubit read 1."""
import ast,json,math,sys
import numpy as np
tree=ast.parse(open(sys.argv[1]).read()); want=('read','verdict'); ns=dict(np=np,math=math,DEP=[10,45],SEQ=6,SHOTS=500,ARMS=['nobar_A','nobar_E','bar_A','bar_E'])
exec(compile(ast.Module([n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in want],[]),'bar21.py','exec'),ns)
C=json.load(open(sys.argv[2])); print(__doc__); print('programs',len(C),'shots',sum(c['shots'] for c in C))
print('\nEVERY PROGRAM: share of shots that came out right, sequences 0 to 5')
for t in ('15-16','95-104'):
    for m in ns['DEP']:
        for a in ns['ARMS']:
            v=[c['success']/c['shots'] for s in range(6) for c in C if (c['target'],c['arm'],c['seq'],c['depth'])==(t,a,s,m)]
            print('  pair %-7s %2d layers %-8s'%(t,m,a),' '.join('%.3f'%x for x in v),'| mean %.3f'%np.mean(v))
for sd in (1,2):
    r=ns['read'](C,sd); print('\nseed',sd,ns['verdict'](r))
    for k,v in r.items(): print('  ',k,'%+.3f [%+.3f, %+.3f]'%v)
print('\nSEQUENCE BY SEQUENCE, 12 in all: did reading the spectators make it worse?')
k={(c['target'],c['arm'],c['seq'],c['depth']):c['success'] for c in C}
for m in ns['DEP']:
    for v,w in(('nobar','no barrier'),('bar','barrier')):
        d=[k[t,v+'_E',s,m]-k[t,v+'_A',s,m] for t in('15-16','95-104') for s in range(6)]
        print('  %2d layers, %-10s worse in %d of 12, same in %d, better in %d'%(m,w,sum(x<0 for x in d),d.count(0),sum(x>0 for x in d)))
