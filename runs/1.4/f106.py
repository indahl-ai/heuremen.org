# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,glob,math,collections
import numpy as np
H=os.path.expanduser; X=H('~/repo/heuremen.org/experiments/'); A=H('~/repo/arxiv_one_readout/'); HELD={84,86}
P=json.load(open(X+'2026-10-21-control-run/backend_properties_ibm_kingston.json'))
cz={tuple(sorted(g['qubits'])) for g in P['gates'] if len(g.get('qubits',[]))==2}
xy={20*r+i:(i,2*r) for r in range(8) for i in range(16)}
for q in range(156):
    if q not in xy:
        xs={xy[(set(e)-{q}).pop()][0] for e in cz if q in e and (set(e)-{q}).pop() in xy}; y=2*(q//20)+1; xy[q]=(min(xs),y); assert len(xs)==1
def mean(z,reg,ix,n):
    a=np.concatenate([z[f'{reg}_{i}'] for i in ix])
    if a.dtype!=np.int8 and a.shape[1]!=n: a=np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:n]
    return 1-2*a.astype(float).mean(0), len(a)
def turn(z,meta,n,Ns,sel):
    None
    tot=None;
    for N in Ns:
        ph=0; v=0
        for mode,s in(('M',1),('D',-1)):
            r={}
            for st in('X','Y'):
                ix=sel(mode,N,st); assert ix,(mode,N,st); r[st]=mean(z,'fin',ix,n)
            (x,k),(y,_)=r['X'],r['Y']; R=x*x+y*y; ph=ph+s*np.arctan2(y,x); v=v+(y*y*(1-x*x)+x*x*(1-y*y))/k/np.maximum(R,1e-9)**2
        p=np.degrees((ph+np.pi)%(2*np.pi)-np.pi)
        tot=p if tot is None else p+360*np.round((tot*N/prev-p)/360)
        prev=N
    return tot/Ns[-1], np.degrees(np.sqrt(v))/Ns[-1]
RUNS=[]
def add(name,chip,R,S,t,e,br): RUNS.append((name,chip,list(R),list(S),t,e,br))
st2={'X':'XX','Y':'YY'}
for tag,f,c in [('CR','2026-10-21-control-run',c) for c in('fez','kingston','marrakesh')]+[('DR','2026-10-22-dose-repeat','fez')]:
    j=json.load(open(X+f+f'/job_ibm_{c}.json')); z=np.load(X+f+f'/raw_ibm_{c}.npz'); S=j['S']; m=j['meta']
    for arm,K,R,Ns in(('C',1,j['K1'],(8,)),('C',10,j['K10'],(8,)),('S',39,j['E'],(2,4,8))):
        sel=lambda mode,N,st,arm=arm,K=K:[i for i,q in enumerate(m) if q['arm']==arm and q['K']==K and q['mode']==mode and q['N']==N and q.get('setting')==st2[st]]
        add(f'{tag}{K}',c,R,S,*turn(z,m,len(S),Ns,sel),len(Ns)>1)
for c in('fez','kingston','marrakesh'):
    d=X+'2026-10-22-deciding-runs/'; j=json.load(open(d+f'job_distance_ibm_{c}.json')); z=np.load(d+f'raw_distance_ibm_{c}.npz'); I=j['info']
    for lay in('ball','spread'):
        sel=lambda mode,N,st,lay=lay:[i for i,q in enumerate(j['meta']) if q.get('layout')==lay and q['mode']==mode and q['N']==N and q['setting']==st2[st]]
        add('DIST_'+lay,c,I['E_'+lay],I['S_'+lay],*turn(z,j['meta'],len(I['S_'+lay]),(8,),sel),False)
    d=A+'reach_run/'; j=json.load(open(d+f'job_reach_ibm_{c}.json')); z=np.load(d+f'raw_reach_ibm_{c}.npz'); I=j['info']
    for k,l in enumerate(I['layouts']):
        sel=lambda mode,N,st,k=k:[i for i,q in enumerate(j['meta']) if q.get('layout')==k and q['mode']==mode and q['N']==N and q['setting']==st2[st]]
        add(f"REACH_c{l['centre']}",c,l['E'],l['S'],*turn(z,j['meta'],len(l['S']),(I['N'],),sel),False)
    for f,nm in((A+'length_run/','LEN'),(X+'2026-10-22-length-repeat/','LENrep')):
        for jf in sorted(glob.glob(f+f'job_ibm_{c}*.json')):
            tag=os.path.basename(jf)[4:-5]; j=json.load(open(jf)); z=np.load(f+f'raw_{tag}.npz'); m=j['meta']
            sel=lambda mode,N,st,m=m:[i for i,q in enumerate(m) if q.get('arm')=='S' and q.get('length')=='L1' and q['mode']==mode and q['N']==N and q['basis']==st and q.get('arm') in ('A',None,m[0].get('arm')) ]
            arms=collections.Counter(q.get('arm') for q in m if q.get('length')=='L1')
            sel=lambda mode,N,st,m=m:[i for i,q in enumerate(m) if q.get('arm')=='S' and q.get('length')=='L1' and q['mode']==mode and q['N']==N and q['basis']==st]
            add(f'{nm}_{tag}',c,j['E'],j['S'],*turn(z,m,len(j['S']),(4,8),sel),True)
            print('length job',tag,'L1 arms',dict(arms))
obs=[]; far=[]
pd=lambda a,b: math.dist(xy[a],xy[b])
for name,c,R,S,t,e,br in RUNS:
    for i,q in enumerate(S):
        if q in HELD: continue
        near=[r for r in R if pd(q,r)<=2.0+1e-9]; z=t[i]/e[i]
        o=dict(run=name,chip=c,q=q,t=float(t[i]),z=float(z),br=br)
        if len(near)==1:
            r=near[0]; x,y=xy[r]; o.update(r=r,interior=not(x<=0 or x>=15 or y<=0 or y>=14),dx=xy[q][0]-x,dy=xy[q][1]-y); obs.append(o)
        elif not near: far.append(o)
json.dump(dict(obs=obs,far=far),open('f106_units.json','w'))
def line(tag,g):
    pairs=collections.defaultdict(list)
    for o in g: pairs[o['chip'],o.get('r'),o['q']].append(o)
    cm=sum(1 for v in pairs.values() if any(o['z']<=-3 for o in v)); cp=[k for k,v in pairs.items() if any(o['z']>=3 for o in v)]
    print(f"  {tag:34s} readings {len(g):4d}: minus {sum(o['t']<0 for o in g):4d} plus {sum(o['t']>0 for o in g):4d}, middle {np.median([o['t'] for o in g]):+.2f} | pairs {len(pairs):4d}: clear minus {cm:3d}, clear plus {len(cp):2d}")
    return cp
for chip in('fez','kingston','marrakesh'):
    g=[o for o in obs if o['chip']==chip]; I=[o for o in g if o['interior']]
    print(f"\n{chip}: runs {sum(1 for r in RUNS if r[1]==chip)}, pulsed qubits with one-reader neighbors {len({o['r'] for o in g})}, of them inside the chip {len({o['r'] for o in I})}")
    cp=line('inside pulsed qubit, all sides',I)
    for nm,f in(('left',lambda o:o['dx']<0),('right',lambda o:o['dx']>0),('above',lambda o:o['dy']<0),('below',lambda o:o['dy']>0)): line(' side '+nm,[o for o in I if f(o)])
    line('edge pulsed qubit',[o for o in g if not o['interior']])
    cf=[o for o in far if o['chip']==chip]; print(f"  no pulsed qubit within 2.0        readings {len(cf)}: minus {sum(o['t']<0 for o in cf)} plus {sum(o['t']>0 for o in cf)}, middle {np.median([o['t'] for o in cf]):+.2f}, clear minus {sum(o['z']<=-3 for o in cf)} clear plus {sum(o['z']>=3 for o in cf)}")
    plus=[o for o in g if o['z']>=3]
    print('  every clear plus reading (run, pair pulsed>neighbor, deg, errors, branch checked):', ' | '.join(f"{o['run']} q{o['r']}>q{o['q']} {o['t']:+.1f} z{o['z']:.0f} {'yes' if o['br'] else 'NO'}" for o in plus) or 'none')
