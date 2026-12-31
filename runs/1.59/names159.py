# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,collections,numpy as np
sys.path.insert(0,os.environ.get('LIB',os.path.expanduser('~/repo/papers/findings/recount_1.59/reviewer')))
import recount_1_59 as R
R.D=R.Data(sys.argv[1]) if not hasattr(R,'D') else R.D
def one(l):
    h=collections.defaultdict(list); b0=np.nanmedian([r['rate'] for r in l]); n=d=0
    for r in l: h[(r['run'],r['ref'])].append(r)
    for g in h.values():
        r=g[0]; y=np.mean([np.log(x['pk']/x['pd']) for x in g]); v=sum(x['vk'] for x in g)/len(g)**2+r['vd']; n+=r['t']*y/v; d+=r['t']**2/v
    return -n/d,d**-.5,b0
for c in ('kingston','pittsburgh','fez','aachen'):
    rs=R.collect(c); by=collections.defaultdict(list); [by[r['q']].append(r) for r in rs]; r0=1/R.est(rs,'matched')[4]
    o=[]
    for q,l in by.items():
        e,s,b=one(l);
        half=[one([r for r in l if r['run']%2==k]) if any(r['run']%2==k for r in l) else (np.nan,np.nan,0) for k in (0,1)]
        o.append((e/s,q,100*e/b,100*s/b,min(r['dist'] for r in l),len({r['run'] for r in l}),[None if x[0]!=x[0] else round(100*x[0]/b) for x in half],1/b))
    o.sort(reverse=True); z=np.array([x[0] for x in o])
    print(f'\n{c}: {len(o)} neighbors, up {sum(z>0)}, down {sum(z<0)}; over 2 errors up {sum(z>2)}, down {sum(z<-2)}; over 3 up {sum(z>3)}, down {sum(z<-3)}; spread over error {z.std():.2f}')
    for x in o:
        if abs(x[0])>2 or x[4]==1: print(f'  q{x[1]:<4d} extra {x[2]:+6.1f}% of its own plain loss, error {x[3]:.1f} ({x[0]:+.1f} errors), links to nearest read qubit {x[4]}, runs {x[5]}, even and odd runs {x[6]}, lifetime {x[7]:.0f} us')
    if c=='kingston':
        l=[r for r in by[47]]
        for nm,s in (('runs 1191 to 1193 (finding 1.66)',[r for r in l if 1191<=r['run']<=1193]),('its other runs, one to four readouts',[r for r in l if not 1191<=r['run']<=1193])): e,s1,b=one(s); print(f'  q47, {nm}: extra {100*e/b:+.1f}%, error {100*s1/b:.1f}')
        for k in (1,2,3,4,6,9): e,s1,b=one([r for r in l if r['k']==k]); print(f'  q47, {k} readouts: extra {100*e/b:+.1f}%, error {100*s1/b:.1f}')
        x=R.est([r for r in rs if r['q']!=47],'matched'); print(f'  all but q47: {x[1]:+.1f}% [{x[2]:+.1f}, {x[3]:+.1f}]')

rg=np.random.default_rng(7)
