# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import os,re,json,numpy as np
src=open(os.path.expanduser('~/work/second check/late_dip/episode.py')).read().split("print('A. WHO ELSE")[0]; exec(src)
print('Readout train less dark hold: same length, same reader state, same job. Points of energy left. Three states x two hands.')
PAIR=[('K','D0'),('S1','D1'),('SH','DH')]; RR=(1191,1192,1193); E=[q for q in range(156) if all(R[r].p('T0')[0][q]>.8 and abs(R[r].u('T0|X')[:,q].mean()-R[r].u('T0|Y')[:,q].mean())<.12 for r in RR)]
def d(r,k):
    o=[]
    for a,b in PAIR:
        for h in 'XY':
            x,y=R[r].u(f'{a}{k}|{h}'),R[r].u(f'{b}{k}|{h}'); o.append((x.mean(0)-y.mean(0),np.sqrt(x.var(0)/len(x)+y.var(0)/len(y))))
    return np.array([v[0] for v in o]),np.array([v[1] for v in o])
for q in(47,145):
    for r in RR:
        print(f'  q{q} {r} {R[r].when} '+'  '.join(f'{k*2.18:.0f}us {100*a[:,q].mean():+.1f}±{100*np.sqrt((s[:,q]**2).sum())/6:.1f} ({(a[:,q]>0).sum()}/6 up)' for k in(3,4,6,9) for a,s in[d(r,k)]))
res=[]
for q in E:
    a=np.concatenate([d(r,9)[0][:,q] for r in RR]); s=np.concatenate([d(r,9)[1][:,q] for r in RR]); res.append((q,a.mean(),np.sqrt((s**2).sum())/len(s),(a>0).sum()))
print(f'  All {len(E)} neighbors at 20 us, 3 jobs together, highest first:'); print('   '+' '.join(f'q{q} {100*a:+.1f}±{100*s:.1f} ({n}/18)' for q,a,s,n in sorted(res,key=lambda t:-t[1])))
print('  more left with readouts:',sum(t[1]>0 for t in res),'less:',sum(t[1]<0 for t in res))
print('Two darks against each other at 20 us (dark holds late in the job less plain wait early in the job):')
for q in(47,145): print(f'  q{q}',[f'{100*(np.mean([R[r].u(f"{b}9|{h}")[:,q].mean() for b in("D0","D1","DH") for h in "XY"])-R[r].p("T20")[0][q]):+.1f}' for r in RR],'points, error about 1.7')
print('Fire order in 1171-1173: ',[(i,c['key']) for i,c in enumerate(json.load(open(f'{B}1172_look_ledger.json'))['circuits']) if re.match(r'^(T60|T120|T240|K32|S132|SH32)\|',c['key'])])
