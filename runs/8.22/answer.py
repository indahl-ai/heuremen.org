# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""PLAN_GX339_2004.md with Addendum 1: THE ANSWER. Written after both plants and the star circles were read, before any 2004 tie was opened. second check, 30 Dec 2026.
First setting = steps only, grid own. Chance = weakest of three clocks and seeds 1, 2. PASS: under 5 in 1,000 on one night, or under 1 in 100 for both joined.
NOT THERE at 2010's strength: joined chance over 5 in 100 on every clock, and the plant caught 80 in 100 (plant3_both_out.txt: 200 of 200). Otherwise CANNOT TELL.
Printed beside, not the test: 2010-style grid (clock), the marked runs out and alone, the other settings, the joined size that ignores angle (a lead), every run by name."""
import sys; sys.dont_write_bytecode=True
import numpy as np, tie as T; W=T.W; CK=('series','picture','event')
MARK={1:['S008','S409','S410'],2:['S008','S010','S011','S408','S409','S411','S415','S416','S417','S418','S419','S420','S421','S422','S423','S424']}
print(__doc__)
def free(Q,N=20000,seed=1):
    w=np.array([t[2] for t in Q]); w=w/w.sum(); r=np.random.default_rng(seed); s=sum(w[i]*abs(Q[i][0]) for i in range(len(Q))); d=sum(w[i]*abs(r.choice(Q[i][1],N)) for i in range(len(Q))); return s,d.mean(),(1+(d>=s).sum())/(N+1)
B={}
for g in('own','clock'):
    for n in(1,2):
        for c in CK: S=T.runs('n%d_%s_%s.npz'%(n,g,c)); B[g,n,c]=S,T.table(S)
def show(nm,pick,g='own'):
    out=[]
    for c in CK:
        Q=pick(g,c); a=[W.join(Q,seed=s) for s in(1,2)]; out.append(a);
    ch=max(x[2] for a in out for x in a); print('  %-34s %2d runs | '%(nm,len(pick(g,'series')))+' | '.join('%s size %.4f at %+4.0f, chance %.4f %.4f'%(c,a[0][0],a[0][1],a[0][2],a[1][2]) for c,a in zip(CK,out))+' | WEAKEST %.4f'%ch); return ch,min(x[2] for a in out for x in a)
al=lambda n:lambda g,c:[t for m in n for t in B[g,m,c][1].values()]
sub=lambda n,inn:lambda g,c:[t for m in n for k,t in B[g,m,c][1].items() if (k in MARK[m])==inn]
for g in('own','clock'):
    print('\nGRID '+g+(' (THE TEST)' if g=='own' else ' (2010-style, beside)')); R=[show(nm,al(n),g) for nm,n in(('night 1',(1,)),('night 2',(2,)),('both joined',(1,2)))]
    if g=='own':
        ok=R[0][0]<.005 or R[1][0]<.005 or R[2][0]<.01; print('  VERDICT: '+('PASS' if ok else "NOT THERE at 2010's strength" if R[2][1]>.05 else 'CANNOT TELL'))
    for nm,n in(('night 1',(1,)),('night 2',(2,)),('both joined',(1,2))): show(nm+', edge runs out',sub(n,False),g); show(nm+', edge runs alone',sub(n,True),g)
print('\nOTHER SETTINGS, grid own, both joined')
for nm,kw in T.CH[1:]:
    X={c:[t for n in(1,2) for t in T.table(B['own',n,c][0],**kw).values()] for c in CK}; show(nm,lambda g,c:X[c])
print('\nLEAD, NOT A TEST: joined size ignoring angle, against slid copies')
for nm,n in(('night 1',(1,)),('night 2',(2,)),('both',(1,2))): print('  %-8s '%nm+' | '.join('%s %.4f, slid copies %.4f, chance %.4f'%((c,)+free(al(n)('own',c))) for c in CK))
print('\nEVERY RUN BY NAME, grid own: seconds both good; size, angle, own chance on each clock; * = circle crosses the window edge')
for n in(1,2):
    for k in B['own',n,'series'][1]:
        print('  night %d %s%s %5.0f s | '%(n,k,'*' if k in MARK[n] else ' ',B['own',n,'series'][1][k][2])+' | '.join('%s %.3f %+4.0f %.3f'%(c,abs(t[0]),np.degrees(np.angle(t[0])),(1+(abs(t[1])>=abs(t[0])).sum())/(len(t[1])+1)) for c in CK for t in[B['own',n,c][1][k]]))
