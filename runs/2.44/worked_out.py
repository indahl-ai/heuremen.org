# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import re,os,collections,math,json
P=os.path.expanduser('~/repo/papers/findings/'); K=os.path.expanduser('~/repo/the_show/runs/2026-10-31-keystone/')
R=[l for l in open(P+'rerun2/2.24.txt') if '<-q' in l and ' | dip ' in l]; C=collections.Counter(l.rsplit('|',1)[1].strip() for l in R); H={k.split('; ')[1]:v for k,v in C.items() if k.startswith('HOLDS IT')}
print('2.24 pairs that held',sum(H.values()),'| followed to the return',sum(v for k,v in H.items() if 'GRID' not in k),'| as calculated',H['HOME AS FORETOLD'],'| stronger',H['COMES HOME TALL'],'| weaker',H['COMES HOME SHORT'],'| cannot tell',H["CAN'T TELL"])
A={'beryllium':(234.86,5.52e8),'magnesium':(285.21,4.91e8),'calcium':(422.67,2.18e8),'strontium':(460.73,2.01e8),'radium':(482.59,1.770e8),'barium':(553.55,1.190e8)}
print('2.44 line strength, 1.4992e-16 x wavelength in angstroms squared x 3 x rate: '+', '.join('%s %.2f'%(k,1.4992e-16*(10*w)**2*3*a) for k,(w,a) in A.items()))
o=json.load(open(K+'committed_kicks_ibm_kingston.json'))['kicks_deg_per_readout']; f=json.load(open(K+'fresh_kicks_ibm_kingston.json'))['kicks']
print('2.20 degrees a pulse, ten-day-old set then fresh: '+', '.join('q%s %.1f then %.1f'%(q,o[q][-1],f[q]['k4']) for q in('3','16','23')))
print('2.38 a full cycle, 2 x pi = %.2f'%(2*math.pi))
print('8.11 shared time 4496 s = %.1f minutes'%(4496/60))
