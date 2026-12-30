# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import io,contextlib,collections
with contextlib.redirect_stdout(io.StringIO()): exec(open('patch_own.py').read())
base=list(runs); ball=[]
for c in('fez','kingston','marrakesh'):
    f=E+'2026-10-22-deciding-runs/';j=json.load(open(f+f'job_distance_ibm_{c}.json'));z=np.load(f+f'raw_distance_ibm_{c}.npz');S=j['info']['S_ball']
    t,e=turns(z,j['meta'],lambda m:m.get('layout')=='ball',len(S));ball.append((c,'ball',j['info']['E_ball'],dict(zip(S,zip(t,e)))))
def go(rr):
    global runs,D
    runs=rr;D=[links(edges,r[2])[0] for r in rr];return matched(rows())
def cnt(M):
    P=[(k,l,d) for k,v in M.items() for l in v[True] for d in v[False]]
    return f'readings lit {sum(r[4] for v in M.values() for r in v[True])}/{sum(len(v[True]) for v in M.values())} dark {sum(r[4] for v in M.values() for r in v[False])}/{sum(len(v[False]) for v in M.values())} | pairs lit {sum(p[1][4] for p in P)}/{len(P)} dark {sum(p[2][4] for p in P)}/{len(P)} | sets {len(M)}',P
nod=[r for r in base if not r[1].startswith('10-22')]
for nm,rr in(('mine as sent',base),('without the 22 Oct Fez repeat',nod),('without it, with the ball run (Seat inputs)',nod+ball),('everything',base+ball)): print(nm,':',cnt(go(rr))[0])
M=go(base+ball); print('\nBALL PAIRS, own reader')
for k,v in sorted(M.items()):
    for r in v[True]:
        if r[7]=='ball': print('  ',k[0],f'q{k[1]} links {k[2]} lit {r[5]:+.1f}({r[6]:.1f}) {"LOUD" if r[4] else ""} | dark',', '.join(f'{d[5]:+.1f}({d[6]:.1f}) {d[7]}' for d in v[False]))
print('any ball reading dark in a set:',[k for k,v in M.items() if any(r[7]=='ball' for r in v[False])])
print('\n22 OCT FEZ READINGS IN SETS');
for k,v in sorted(M.items()):
    x=[('lit' if s else 'dark',f'{r[5]:+.1f}({r[6]:.1f}) {r[7]}') for s in(True,False) for r in v[s] if r[7].startswith('10-22')]
    if x: print('  ',k[0],f'q{k[1]} links {k[2]}',x)
def xy(q):
    r,k=divmod(q,20);return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
L={(r[0],r[1]):r[2] for r in runs}
print('\nHOW MANY PULSED WITHIN 4.3 PLACES: dark has as many or more'); eq=more=0;tot=0
for k,v in sorted(M.items()):
    n=lambda r:sum(math.dist(xy(k[1]),xy(m))<=4.3 for m in L[(k[0],r[7])])
    for l in v[True]:
        for d in v[False]:
            tot+=1;a,b=n(l),n(d)
            if b>=a: more+=1;eq+=a==b; print('  ',k[0],f'q{k[1]} links {k[2]} LIT {l[5]:+.1f}({l[6]:.1f}) {l[7]} n{a} {"LOUD" if l[4] else ""} | DARK {d[5]:+.1f}({d[6]:.1f}) {d[7]} n{b} {"LOUD" if d[4] else ""}')
print('pairs',tot,'dark as many or more',more,'exactly equal',eq)
