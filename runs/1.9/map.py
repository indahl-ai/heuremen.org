# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import four as F, numpy as np, json, collections, math
R=F.R; rng=np.random.default_rng(96)
def geo(c):
    P=json.load(open(R+'reach_run/props_reach_ibm_%s.json'%c)); nb=collections.defaultdict(set)
    for g in P['gates']:
        if len(g['qubits'])==2: a,b=g['qubits']; nb[a].add(b); nb[b].add(a)
    xy={q:(q%20,2*(q//20)) for q in range(156) if q%20<16}
    for q in range(156):
        if q%20>=16: x={xy[n][0] for n in nb[q]}; assert len(x)==1; xy[q]=(x.pop(),2*(q//20)+1)
    st={}
    for s in range(156):
        d={s:0}; f=[s]
        while f: f=[v for u in f for v in nb[u] if v not in d and not d.update({v:d[u]+1})]
        st[s]=d
    return xy,st
def turn(J,z,n,N=8,reg='fin',**kw):
    o={}
    for m in 'DM':
        v=[]
        for s in('XX','YY'):
            ii=[i for i,x in enumerate(J['meta']) if x['mode']==m and x['setting']==s and x['N']==N and all(x.get(k)==y for k,y in kw.items())]; assert ii,(kw,m,s)
            a=np.concatenate([F.ones(z['%s_%d'%(reg,i)],n) for i in ii]); v.append(1-2*a.mean(0)); k=len(a)
        o[m]=(v[0]+1j*v[1],k)
    t=np.degrees(np.angle(o['M'][0]*np.conj(o['D'][0]))); e=np.degrees(np.sqrt(sum(1/(k*abs(a)**2) for a,k in o.values()))); return t,e
rows=[]
for c in F.CH:
    xy,st=geo(c)
    def add(tag,E,S,te):
        for i,q in enumerate(S):
            if q in E: continue
            rows.append(dict(c=c,tag=tag,q=q,t=te[0][i]/8,e=te[1][i]/8,plan=min(math.dist(xy[q],xy[l]) for l in E),wire=min(st[q].get(l,99) for l in E),held=q in F.HELD[c],nE=len(E)))
    for d in ['control_run']+(['dose_repeat'] if c=='fez' else []):
        J,z=F.load(d,c)
        for K,E in((1,J['K1']),(10,J['K10'])): add(('q0 alone' if K==1 else 'ten lit')+(' day 2' if d!='control_run' else ''),E,J['S'],turn(J,z,len(J['S']),arm='C',K=K))
    J=json.load(open(R+'reach_run/job_reach_ibm_%s.json'%c)); z=np.load(R+'reach_run/raw_reach_ibm_%s.npz'%c); ly=J['info']['layouts']; key=[k for k in J['meta'][0] if 'layout' in k.lower() or k in('l','ball')][0]; reg=[k for k in z.files if 'fin' in k][0].rsplit('_',1)[0]
    for v in sorted({m[key] for m in J['meta'] if m['N']==8 and m[key]>=0}): add('reach %s'%v,ly[v]['E'],ly[v]['S'],turn(J,z,len(ly[v]['S']),reg=reg,**{key:v}))
    J=json.load(open(R+'deciding_runs/job_distance_ibm_%s.json'%c)); z=np.load(R+'deciding_runs/raw_distance_ibm_%s.npz'%c); I=J['info']; reg=[k for k in z.files if 'fin' in k][0].rsplit('_',1)[0]
    for v in('ball','spread'): add('distance '+v,I['E_'+v],I['S_'+v],turn(J,z,len(I['S_'+v]),reg=reg,layout=v))
    print(c,'lit in each:',{t:n for t,n in {(r['tag'],r['nE']) for r in rows if r['c']==c}})
G=lambda **k:[r for r in rows if not r['held'] and all(r[a]==b for a,b in k.items())]
loud=lambda r:abs(r['t'])>1 and abs(r['t'])>3*r['e']
print('\nq0 ALONE, by name: every qubit within 4.2 on the plan, or within 5 wire steps')
for c in F.CH:
    for tag in sorted({r['tag'] for r in rows if r['c']==c and r['tag'].startswith('q0')}):
        L=[r for r in rows if r['c']==c and r['tag']==tag]; print(' ',c,tag,'|',', '.join('q%d plan %.1f wire %d: %.2f (%.2f)%s%s'%(r['q'],r['plan'],r['wire'],r['t'],r['e'],' TURNED' if loud(r) else '',' held' if r['held'] else '') for r in sorted(L,key=lambda r:r['plan']) if r['plan']<4.2 or r['wire']<=5))
        for nm,LL in(('held out',[r for r in L if not r['held']]),('every seat',L)): n=[r for r in LL if r['plan']<=3.7]; f=[r for r in LL if r['plan']>3.7]; print('     %s: within 3.7 on the plan %d of %d turned; farther %d of %d (%s)'%(nm,sum(map(loud,n)),len(n),sum(map(loud,f)),len(f),['q%d %.1f'%(r['q'],r['t']) for r in f if loud(r)]))
print('\nPLAN AGAINST WIRES, all runs with few or clumped lit qubits. Turned more than 1 degree a pulse and past 3 errors')
fr=lambda L:'%d of %d'%(sum(map(loud,L)),len(L))
for nm,sel in(('q0 alone',lambda r:r['tag'].startswith('q0')),('ten lit',lambda r:r['tag'].startswith('ten')),('reach layouts',lambda r:r['tag'].startswith('reach')),('distance ball',lambda r:r['tag']=='distance ball'),('all but q0',lambda r:not r['tag'].startswith('q0') and r['tag']!='distance spread')):
    for c in F.CH+('all',):
        L=[r for r in rows if sel(r) and not r['held'] and (c=='all' or r['c']==c)]
        print('  %-14s %-9s close on plan (2.3 or less), far by wire (4 or more): %s | far on both: %s | next door by wire (2 or less): %s'%(nm,c,fr([r for r in L if r['plan']<=2.3 and r['wire']>=4]),fr([r for r in L if r['plan']>2.3 and r['wire']>=4]),fr([r for r in L if r['wire']<=2])))
rk=lambda v:np.argsort(np.argsort(v)).astype(float)
def part(a,b,h):
    X=np.c_[np.ones(len(h)),rk(h)]; ra,rb=[y-X@np.linalg.lstsq(X,y,rcond=None)[0] for y in(rk(a),rk(b))]; return np.corrcoef(ra,rb)[0,1]
print('\nRank of size against distance, holding the other one (minus = nearer turns more)')
for tag in('q0 alone','ten lit','reach 0','reach 1','reach 2','reach 3','distance ball'):
    for c in F.CH:
        L=G(c=c,tag=tag)
        if len(L)<20: continue
        s,p,w=[np.array([abs(r[k]) for r in L],float) for k in('t','plan','wire')]; p=p+rng.normal(0,1e-6,len(p)); b=[(part(s[i],p[i],w[i]),part(s[i],w[i],p[i])) for i in rng.integers(0,len(s),(1500,len(s)))]; d=np.array(b); print('  %-13s %-9s plan holding wires %+.2f [%+.2f, %+.2f] | wires holding plan %+.2f [%+.2f, %+.2f] | n %d'%(tag,c,part(s,p,w),*np.percentile(d[:,0],[2.5,97.5]),part(s,w,p),*np.percentile(d[:,1],[2.5,97.5]),len(s)))
print('\nq1, q2, q3 IN EVERY RUN (nearest lit, plan distance)')
for r in rows:
    if r['q'] in(1,2,3): print('  %-9s %-15s q%d %+.2f (%.2f) plan %.1f wire %d'%(r['c'],r['tag'],r['q'],r['t'],r['e'],r['plan'],r['wire']))
print('\nSTRICT: same number of wire steps, close on the plan against far on it. Every run but the 39 spread out. Counted by qubit too, since a qubit comes up in several runs')
U=[r for r in rows if not r['held'] and r['tag']!='distance spread']
def cmp(L,A,B,key,seed=1):

    def f(LL):
        t=w=0; c=collections.defaultdict(lambda:[[],[]])
        for r in LL:
            if A(r): c[key(r)][0].append(loud(r))
            elif B(r): c[key(r)][1].append(loud(r))
        a=[(len(x),np.mean(x),np.mean(y)) for x,y in c.values() if x and y]; n=sum(x[0] for x in a); return (sum(k*x for k,x,_ in a)/n,sum(k*y for k,_,y in a)/n,n) if n else (np.nan,np.nan,0)
    p,q,n=f(L); by=collections.defaultdict(list); [by[r['c'],r['q']].append(r) for r in L]; K=list(by); g=np.random.default_rng(seed); b=[(lambda x:x[0]-x[1])(f([r for i in g.integers(0,len(K),len(K)) for r in by[K[i]]])) for _ in range(1000)]
    return 'turned %.0f in 100 of %d against %.0f in 100, gap %.0f [%.0f, %.0f]; %d different qubits'%(100*p,n,100*q,100*(p-q),*(100*np.nanpercentile(b,[2.5,97.5])),len({(r['c'],r['q']) for r in L if A(r)}))
for c in F.CH+('all',):
    L=[r for r in U if c=='all' or r['c']==c]
    print('  %-9s 4 or more wire steps, matched on steps: plan 2.3 or less against more | '%c,cmp([r for r in L if r['wire']>=4],lambda r:r['plan']<=2.3,lambda r:r['plan']>2.3,lambda r:(r['c'],r['tag'].split()[0],r['wire'])))
    print('  %-9s plan 2.3 or less, matched on plan distance: 4 or more wire steps against 3 or fewer | '%'',cmp([r for r in L if r['plan']<=2.3],lambda r:r['wire']>=4,lambda r:r['wire']<=3,lambda r:(r['c'],r['tag'].split()[0],round(r['plan'],1))))
print('  who: close on the plan, 4 or more by wire, turned:',{c:sorted({r['q'] for r in U if r['c']==c and r['plan']<=2.3 and r['wire']>=4 and loud(r)}) for c in F.CH}); print('  and stayed quiet every time:',{c:sorted({r['q'] for r in U if r['c']==c and r['plan']<=2.3 and r['wire']>=4}-{r['q'] for r in U if r['c']==c and r['plan']<=2.3 and r['wire']>=4 and loud(r)}) for c in F.CH})
