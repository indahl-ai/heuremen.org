# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.36: a pair's turn a pulse, read at four pulses only, so a turn past 45 degrees a pulse is read one circle (90) out. The sum of its two qubits' own turns (21 October, two, four and eight pulses, full circle) picks the circle. Marrakesh's turns had shrunk to 0.64 by 31 October (finding 2.23), so its sums are used whole and at 0.64. 2 January 2027, after seeing the data."""
import sys,os; sys.dont_write_bytecode=True; H=os.path.expanduser('~/repo/the_show/runs/2026-10-31-keystone'); sys.path.insert(0,H)
from allcounts import *
import keystone as K
print(__doc__); g=np.random.default_rng(1)
for c in('kingston','marrakesh'):
    chip='ibm_'+c; keys=[tuple(k) for k in json.load(open(f'{H}/job_keystone_{chip}.json'))['keys']]; Z={l:np.load(f'{H}/raw_keystone_{chip}_{l}.npz') for l in 'AB'}; pairs=[tuple(p) for p in K.table(chip)['pairs']]
    r=K.read_P({(k[1],k[2]):[Z[l][f'fin_{keys.index(k)}'] for l in 'AB'] for k in keys if k[0]=='P'},pairs,g); t=wrap(np.degrees(r['M']['phi']-r['D']['phi']))/4; S,C=control(c); k=dict(zip(S,fit({n:angle(C,n) for n in(2,4,8)})[0])); s=np.array([k[a]+k[b] for a,b in pairs]); print('\n%s, %d pairs. As posted: %s'%(c,len(pairs),med(t)))
    for f in((1.,) if c=='kingston' else (1.,.64)):
        u=t+90*np.round((f*s-t)/90); print('   circle from the sums times %.2f: %s | moved: %s'%(f,med(u),['q%d q%d %.0f to %.0f, sum %.0f, no-light signal %.2f'%(*pairs[i],t[i],u[i],f*s[i],r['D']['conc'][i]) for i in np.where(abs(u-t)>1)[0]]))
