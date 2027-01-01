# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
# One line is changed for posting: this reads each qubit's lifetime from cepheus_t1_points.txt. Ours reads the same numbers from Amazon's full record.

import json,glob,os,collections,numpy as np
B=os.path.expanduser('~/repo/experts/rigetti/kick_test/'); L=collections.defaultdict(list)
def dur(g):
    t=[0,0]
    for x in g:
        if x[0]=='cz': m=max(t)+.080; t=[m,m]
        elif x[0]=='rx': t[x[1]]+=.040
    return max(t)
for f in glob.glob(B+'tasks/task_*_[012].json'):
    seen=set()
    for p in json.load(open(f))['programs']:
        if (p['seq'],p['depth']) not in seen: seen.add((p['seq'],p['depth'])); L[p['depth']].append(dur(p['gates']))
D=sorted(L); m=np.array([np.mean(L[d]) for d in D]); a,b=np.polyfit(D,m,1); print('(a) sequence length us',dict(zip(D,m.round(2))),f'-> {a*1e3:.0f} ns per layer, {b:.2f} us fixed (undo + flip)')
r=sorted(glob.glob(os.path.expanduser('~/repo/freezer/rounds/20261207T*/r*.json')))
def t1(o,q):
    if isinstance(o,dict):
        for k,v in o.items():
            if str(k)==str(q) and isinstance(v,dict):
                for kk,x in v.items():
                    if kk.lower()=='t1': return x.get('value') if isinstance(x,dict) else x
            z=t1(v,q)
            if z: return z
    return None
src=None
for f in r:
    j=json.load(open(f)); v=t1(j,15)
    if v: src=(f,j); break
if src is None: c={l.split()[0]:{'T1':float(l.split()[1])} for l in open(os.path.expanduser('~/repo/papers/findings/recount_1.46/cepheus_t1_points.txt')) if l[0]!='#'}; src=('published 21 Dec (no 7 Dec T1 in our rounds)',{'x':c})
T=lambda q:t1(src[1],q); print('T1 from',os.path.basename(os.path.dirname(src[0])) or src[0])
P=collections.defaultdict(lambda:collections.defaultdict(list))
for f in glob.glob(B+'late/data/raw/late_*_[01].json'):
    for p in json.load(open(f))['programs']:
        if p['arm']=='early_E':
            for q,o in list(zip(p['measured'],p['ones_per_measured']))[2:]: P[q][p['depth']].append(o/p['shots'])
R=[]
for q,v in P.items():
    d=np.array(sorted(v),float); y=np.array([np.mean(v[x]) for x in d]); k=-np.polyfit(d,np.log(np.maximum(y-.01,1e-3)),1)[0]; x=T(q)
    if x and k>0: R.append(k*x*(1e6 if x<1 else 1))
R=np.array(R); g=np.random.default_rng(1); ci=np.percentile([np.median(g.choice(R,len(R))) for _ in range(2000)],[2.5,97.5]); print(f'(b) fade: {np.median(R)*1e3:.0f} ns per layer [{ci[0]*1e3:.0f}, {ci[1]*1e3:.0f}], {len(R)} qubits')
for n,s,lo,hi in (('all within 3 links',18,15.5,28),('6 at 2 links',15,10,60.5),('6 at 3 links',32,15.5,52)): print(f'damage stops, {n}: {s*a:.1f} us [{lo*a:.1f}, {hi*a:.1f}] by (a); {s*np.median(R):.1f} us by (b)')
