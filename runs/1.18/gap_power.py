# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""How the turn falls with the gap between readout tones, when exactly one qubit of the neighbor's own patch is pulsed. 2 January 2027, defined after seeing the data.
The standard account, stray photons in the neighbor's own resonator, gives a turn that falls as one over the gap squared, a power of 2. Turn in degrees a pulse at eight pulses, against an equal wait in the same job. The usual direction is counted as positive.
At eight pulses a turn past 22.5 degrees a pulse comes round and reads as something else. The 39-qubit layout of the control run and its repeat on fez have 2 and 4 pulses too, so there it can be undone. Elsewhere it can't be checked.
Tones: IBM's settings files of January 2025 for fez and marrakesh. Kingston is read with fez's, which is an assumption.
Range: 95%, percentile, neighbors redrawn 1,000 times, seeds 1 and 2. Needs numpy, tones.json (argument 1) and reach_run.zip (argument 2)."""
import io,json,sys,zipfile,collections,numpy as np
np.set_printoptions(legacy='1.25')
T=json.load(open(sys.argv[1])); Z=zipfile.ZipFile(sys.argv[2]); N=Z.namelist()
def get(end):
    p=[n for n in N if n.endswith(end)]; assert len(p)==1,(end,p); return Z.read(p[0])
js=lambda p:json.loads(get(p)); raw=lambda p:np.load(io.BytesIO(get(p))); nb=collections.defaultdict(set); R=[]
for a,b in js('reach-run/job_reach_ibm_fez.json')['info']['coupling_edges']: nb[a].add(b); nb[b].add(a)
def patch(q):
    if q%20<16: return (q%20//4,q//40)
    s={patch(m) for m in nb[q]}; return s.pop() if len(s)==1 else None
def slot(q): return (q//20%2,q%20%4) if q%20<16 else ('between rows',)
def arrow(z,meta,n,ok,mode,k):
    v=[]
    for st in ('XX','YY'):
        b=np.concatenate([np.unpackbits(z['fin_%d'%i],axis=1)[:,::-1][:,:n] for i,m in enumerate(meta) if m['mode']==mode and m['setting']==st and m['N']==k and ok(m)]); v.append(1-2*b.mean(0))
    return v[0]+1j*v[1],len(b)
def add(c,run,lit,S,z,meta,ok,short):
    t={int(k):1000*v for k,v in T['fez' if c=='kingston' else c].items()}; A={}
    for k in (2,4,8) if short else (8,):
        d,n=arrow(z,meta,len(S),ok,'D',k); p,_=arrow(z,meta,len(S),ok,'M',k); A[k]=-np.degrees(np.angle(p*np.conj(d))); e=np.degrees(np.hypot(1/abs(d),1/np.maximum(abs(p),1e-9))/np.sqrt(n))/k
    for i,q in enumerate(S):
        r8=A[8][i]/8; x=r8
        if short:
            g=A[2][i]/2; g=min((A[4][i]/4+90*j for j in (-1,0,1)),key=lambda v:abs(v-g)); x=min((r8+45*j for j in range(-3,4)),key=lambda v:abs(v-g))
        own=[m for m in lit if patch(m)==patch(q) and patch(q) is not None]
        R.append(dict(c=c,run=run,q=q,t8=r8,t=x,e=e[i],w=abs(d[i]),p=abs(p[i]),own=own,none=patch(q) is None,gap=abs(t[q]-t[own[0]]) if len(own)==1 else None,wrap=abs(x-r8)>1,short=short,near=[(m,round(abs(t[q]-t[m]),1)) for m in lit if m not in own and abs(t[q]-t[m])<10]))
for c in ('fez','marrakesh','kingston'):
    f='reach-run/%s_reach_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    for i,l in enumerate(j['info']['layouts']): add(c,'around q%d'%l['centre'],l['E'],l['S'],z,j['meta'],lambda m:m['layout']==i,False)
    f='deciding-runs/%s_distance_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    for l in ('ball','spread'): add(c,'third run, '+l,j['info']['E_'+l],j['info']['S_'+l],z,j['meta'],lambda m:m['layout']==l,False)
    for d in ('control-run',)+(('dose-repeat',) if c=='fez' else ()):
        j=js(d+'/job_ibm_%s.json'%c); z=raw(d+'/raw_ibm_%s.npz'%c)
        for lay,K,arm,lit in (('39',39,'S',j['E']),('ten',10,'C',j['K10']),('one',1,'C',j['K1'])): add(c,d+' '+lay,lit,j['S'],z,j['meta'],lambda m:m['arm']==arm and m['K']==K,K==39)
G=np.arange(0,4.01,.1)
def lad(g,t):
    best=(9e9,0,0)
    for p in G:
        x=(100/g)**p; o=np.argsort(t/x); cw=np.cumsum(x[o]); b=(t/x)[o][np.searchsorted(cw,cw[-1]/2)]; m=abs(t-b*x).sum()
        if m<best[0]-1e-12: best=(m,p,b)
    return best[1],best[2],best[0]
def bins(g,t):
    q=np.quantile(g,np.linspace(0,1,6)); X=[];Y=[]
    for a,b in zip(q,q[1:]):
        k=(g>=a)&(g<=b); m=np.median(t[k])
        if m>0: X.append(np.log(np.median(g[k])));Y.append(np.log(m))
    return -np.polyfit(X,Y,1)[0] if len(X)>2 else np.nan
def redraw(V,f,seed,n=1000):
    r=np.random.default_rng(seed); K=collections.defaultdict(list)
    for i,v in enumerate(V): K[v['q']].append(i)
    K=[np.array(x) for x in K.values()]; g=np.array([v['gap'] for v in V]); t=np.array([v['t'] for v in V]); o=[]
    for _ in range(n): i=np.concatenate([K[j] for j in r.integers(0,len(K),len(K))]); o.append(f(g[i],t[i]))
    return np.nanpercentile(o,[2.5,97.5])
print(__doc__); print('\nReadings',len(R),'| with exactly one pulsed in the patch',sum(r['gap'] is not None for r in R))
for c in ('fez','marrakesh','kingston'):
    V=[r for r in R if r['c']==c and r['gap'] is not None]; g=np.array([v['gap'] for v in V]); t=np.array([v['t'] for v in V]); p,b,m=lad(g,t); two=b2=None
    x2=(100/g)**2; flat=abs(t-np.median(t)).sum()
    print('\n%s: %d readings on %d neighbors, %d with a waiting signal under 0.1'%(c,len(V),len({v['q'] for v in V}),sum(v['w']<.1 for v in V)))
    print('  power, smallest miss: %.1f'%p,[('%.1f to %.1f'%tuple(redraw(V,lambda g,t:lad(g,t)[0],s))) for s in (1,2)],'| turn at a 100 MHz gap %.1f degrees | miss left, against one flat guess: %.0f%%'%(b,100*m/flat))
    print('  power, middles of five groups: %.1f'%bins(g,t),['%.1f to %.1f'%tuple(redraw(V,bins,s)) for s in (1,2)])
    for lab,W in (('without the light of q11 and q33',[v for v in V if v['own'][0] not in (11,33)]),('layouts where the wrap can be undone',[v for v in V if v['short']])):
        gg=np.array([v['gap'] for v in W]); tt=np.array([v['t'] for v in W]); print('  %s: power %.1f'%(lab,lad(gg,tt)[0]),'%.1f to %.1f'%tuple(redraw(W,lambda g,t:lad(g,t)[0],1)),'on %d readings'%len(W))
    for lo,hi in ((0,100),(100,200),(200,300),(300,450),(450,900)):
        k=(g>=lo)&(g<hi); print('     gap %3d to %3d MHz: %3d readings, middle turn %.2f'%(lo,hi,k.sum(),np.median(t[k])))
    s=[v for v in V if abs(v['t'])>3*v['e']]; print('  past three errors: %d the usual way, %d the other'%(sum(v['t']>0 for v in s),sum(v['t']<0 for v in s)),[('q%d'%v['q'],v['run'],round(v['t'],1)) for v in s if v['t']<0])

    r=np.random.default_rng(5); hit=0; n=100; names=sorted({v['q'] for v in V}); sc=np.log(np.maximum(abs(t),.05)/(b*(100/g)**p)); sd=min(1.5,1.4826*np.median(abs(sc-np.median(sc)))); mid=[]
    for _ in range(n):
        h={q:np.exp(r.normal(0,sd)) for q in names}; W=[dict(v,t=b*(100/v['gap'])**2*h[v['q']]+r.normal(0,v['e'] if v['e']<5 else 5)) for v in V]
        mid.append(lad(g,np.array([w['t'] for w in W]))[0]); a,z_=redraw(W,lambda g,t:lad(g,t)[0],7,150); hit+=a<=2.0001 and z_>=1.9999
    print('  planted power 2, scatter %.1f: middle answer %.1f, range held 2 in %d of %d'%(sd,np.median(mid),hit,n))
print('\nTHE SAME PLACE IN THREE PATCHES: q11, q87 and q123, each the only one pulsed in its patch')
for L in (11,87,123):
    for c in ('fez','marrakesh','kingston'):
        K=collections.defaultdict(list)
        for r in R:
            if r['c']==c and r['own']==[L]: K[r['q']].append(r)
        print('  %-9s q%-3d'%(c,L),' | '.join('q%d %s gap %.0f: %s'%(q,slot(q),K[q][0]['gap'],', '.join('%.1f (%.1f)'%(r['t'],r['e']) for r in K[q])) for q in sorted(K,key=lambda q:str(slot(q))) ) if K else 'none')
print('\nQ34 WITH Q33'); print('  ',[(r['c'],r['run'],round(r['t'],1),round(r['e'],1)) for r in R if r['q']==34 and r['own']==[33]])
W=[r for r in R if r['wrap']]; print('\nTURNS THAT HAD COME ROUND: %d of %d that can be checked'%(len(W),sum(r['short'] for r in R)))
for r in W: print('   %-9s q%-3d %-15s read %6.1f, is %6.1f | patch %s | signal %.2f of %.2f'%(r['c'],r['q'],r['run'],r['t8'],r['t'],'between' if r['none'] else 'pulsed' if r['own'] else 'dark',r['p'],r['w']))
print('   q40 and q80, which 1.18 names:',[(r['c'],r['run'],round(r['t8'],1),round(r['t'],1)) for r in R if r['q'] in (40,80) and r['short']])

q=lambda n,l:[r for r in R if r['q']==n and r['own']==[l]]
a=[round(r['t'],1) for r in q(30,11)]; b=[round(r['t'],1) for r in q(106,87)]; C=[r for r in R if r['short']]
print('\nIN SHORT: one pulsed in the patch,',sum(r['gap'] is not None for r in R),'readings | q30 with q11 pulsed turned',min(a),'to',max(a),'degrees in',len(a),'layouts, gaps',sorted({round(r['gap']) for r in q(30,11)}),'| q106 with q87 pulsed',min(b),'to',max(b),'in',len(b),', gaps',sorted({round(r['gap']) for r in q(106,87)}))
print('  pulsed elsewhere within 10 MHz of q30 in those layouts:',sorted({m for r in q(30,11) for m in r['near']}))
print('  had come round:',sum(r['wrap'] for r in C),'of',len(C),'| of those with the patch dark',sum(r['wrap'] and not r['own'] and not r['none'] for r in C),'of',sum(not r['own'] and not r['none'] for r in C))
def links(a):
    d={a:0}; f=[a]
    for x in f:
        for y in nb[x]:
            if y not in d: d[y]=d[x]+1; f.append(y)
    return d
D={q:links(q) for q in list(nb)}
for r in R: r['gaps']=None
print('\nA CLOSE TONE PULSED IN ANOTHER PATCH, own patch dark. Turned = past 1 degree a pulse and three errors. Qubits between patches are left out here. 10 MHz was picked after looking.')
tot=collections.Counter(); NAM=[]
for c in ('fez','marrakesh','kingston'):
    V=[r for r in R if r['c']==c and not r['none'] and not r['own']]
    for r in V: r['cl']=[m for m,_ in r['near'] if D[r['q']][m]<=6]
    for lab,f in (('close tone within six links',lambda r:r['cl']),('close tone, farther only',lambda r:r['near'] and not r['cl']),('no close tone',lambda r:not r['near'])):
        W=[r for r in V if f(r)]; k=[r for r in W if abs(r['t'])>1 and abs(r['t'])>3*r['e']]; tot[lab]+=len(W); tot[lab+' turned']+=len(k)
        kept=lambda X:np.median([r['p']/r['w'] for r in X if r['w']>=.1]) if X else np.nan
        print('   %-9s %-28s %3d readings on %3d neighbors, turned %2d | middle share of the waiting signal kept: turned %.2f, the rest %.2f'%(c,lab,len(W),len({r['q'] for r in W}),len(k),kept(k),kept([r for r in W if r not in k])))
        for r in k: NAM.append(r['q']); print('        q%-3d %5.1f (%.1f) kept %.2f | close tones %s | %s'%(r['q'],r['t'],r['e'],r['p']/r['w'],', '.join('q%d %.1f MHz %d links'%(m,g,D[r['q']][m]) for m,g in r['near']),r['run']))
print('   all three:',dict(tot))
print('   q30 with its own patch dark and q66, q70 and q74 pulsed:',[(r['c'],r['run'],round(r['t'],1)) for r in R if r['q']==30 and not r['own'] and {66,70,74}<={m for m,_ in r['near']}])
print('   q81 and q85, q103 and q107:',[(r['c'],r['run'],'q%d'%r['q'],round(r['t'],1),'patch '+('pulsed' if r['own'] else 'dark'),'partner '+('pulsed' if r['q']+4 in [m for m,_ in r['near']]+r['own'] else 'not')) for r in R if r['q'] in (81,103) and not r['own']])
B=[r for r in R if r['c']=='marrakesh' and r['q']==56 and not r['own'] and any(m==57 for m,_ in r['near'])]
print('   not counted, almost no signal left to read: marrakesh q56 with q57 pulsed |',[(r['run'],'turn %.1f error %.1f, %.1f errors, kept %.2f'%(r['t'],r['e'],abs(r['t'])/r['e'],r['p']/r['w'])) for r in B])
print('\nIF THE BACKWARD NEAR-TONE READINGS HAD COME ROUND: one pulsed in the patch, tone gap under 100 MHz, eight pulses only, turned the other way past three errors. 45 degrees added to each. A likely reading, not a checked one.')
for c in ('fez','marrakesh','kingston'):
    V=[dict(r) for r in R if r['c']==c and r['gap'] is not None]; k=[r for r in V if not r['short'] and r['gap']<100 and r['t']<-3*r['e']]; names=[('q%d by q%d'%(r['q'],r['own'][0]),round(r['gap']),round(r['t'],1),round(r['t']+45,1),r['run']) for r in k]
    for r in k: r['t']+=45
    g=np.array([v['gap'] for v in V]); t=np.array([v['t'] for v in V]); print('   %-9s'%c,names,'power %.1f'%lad(g,t)[0],['%.1f to %.1f'%tuple(redraw(V,lambda g,t:lad(g,t)[0],s)) for s in (1,2)])
print('   fez q80 with q84 pulsed, patch dark:',[(r['run'],'turn %.2f error %.2f, %.1f errors'%(r['t'],r['e'],abs(r['t'])/r['e'])) for r in R if r['c']=='fez' and r['q']==80 and not r['own'] and 84 in [m for m,_ in r['near']]])
