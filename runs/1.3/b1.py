# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,math,collections,itertools,sys
import numpy as np
H=os.path.expanduser('~/'); g=np.random.default_rng(1230)
exec(compile(open(H+'work/second check/turns/turns.py').read().split('A={}\nfor day')[0],'turns','exec'))
print('== 1.3: limits on the change, 95 in 100, each neighbor signed by the way it turned with one pulsed')
NB=[1,2,3,16,20,21,23,36]
for day,f,c in JOBS:
    A=turns(f,c,'C',1);B=turns(f,c,'C',10); T1,T10,xy=A[0],B[0],A[2]; s=lambda q:np.sign(T1[q][0]); d=np.array([s(q)*(T10[q][0]-T1[q][0]) for q in NB]); e=np.array([math.hypot(T1[q][1],T10[q][1]) for q in NB]); a=np.array([abs(T1[q][0]) for q in NB])
    k=float((d*a/e**2).sum()/(a*a/e**2).sum()); ke=float((a*a/e**2).sum()**-.5); print(f'  {day} {c}: turn with ten over turn with one, all eight fitted together {1+k:.3f} +- {1.96*ke:.3f} | q23 {1+d[6]/a[6]:.3f} +- {1.96*e[6]/a[6]:.3f} | largest change by name q{NB[int(np.argmax(abs(d)))]} {d[np.argmax(abs(d))]:+.2f} | chi2 {np.sum((d/e)**2):.1f} on 8')
    lit=B[1]; print('     nearest other pulsed qubit to q0:',min((round(math.dist(xy[0],xy[l]),1),l) for l in lit if l), '| nearest other pulsed to any of the eight',min((round(math.dist(xy[q],xy[l]),1),q,l) for q in NB for l in lit if l))
print('== 1.4: pairs in settled layouts (br yes), inside the chip')
U=json.load(open(H+'work/second check/ship/f106_units.json'));
for c in('fez','kingston','marrakesh'):
    P=collections.defaultdict(list)
    for o in U['obs']:
        if o['chip']==c and o['interior'] and o['br']: P[o['r'],o['q']].append(o)
    lab=lambda v:'minus' if any(o['z']<=-3 for o in v) and not any(o['z']>=3 for o in v) else 'plus' if any(o['z']>=3 for o in v) else 'unclear'
    n=collections.Counter(lab(v) for v in P.values()); un={k:v for k,v in P.items() if lab(v)=='unclear'}
    print(f"  {c}: {len(P)} pairs {dict(n)}, clear ones from {len({k[0] for k,v in P.items() if lab(v)=='minus'})} pulsed qubits; unclear ones lean",{f'q{r}>q{q}':f"{max(v,key=lambda o:abs(o['z']))['t']:+.2f} ({max(v,key=lambda o:abs(o['z']))['z']:+.1f} err)" for (r,q),v in un.items()})
