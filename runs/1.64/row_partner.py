# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Who loses signal: does it follow one pulsed qubit, the one four places over in the same row? Defined after the data, 31 December 2026. Every qubit in.
Kept = a neighbor's signal after eight pulses over its signal after an equal wait, same job. Lost = kept under 0.90 and past three errors (shot counting).
Row partner = four places over in the same row, either side. On these chips it was built to a close readout pitch. Turned = 3 degrees a pulse or more, past three errors.
Pitches: IBM's published settings of January 2025, for fez and marrakesh. Kingston's aren't published, so no gap is given for it.
Needs numpy, tones.json (argument 1), names_out.txt (argument 2) and the run folder that holds control_run, reach_run and deciding_runs (argument 3)."""
import os,sys,json,re,collections,numpy as np
H=os.path.expanduser('~/repo/'); a=sys.argv[1:]
TONES=a[0] if a else H+'papers/findings/patch_match/tones.json'; NAMES=a[1] if len(a)>1 else H+'papers/findings/named_loss/names_out.txt'; A=(a[2] if len(a)>2 else H+'arxiv_one_readout').rstrip('/')+'/'
CH=('fez','kingston','marrakesh'); T=json.load(open(TONES)); OLD=('control','reach')
def xy(q): r,k=divmod(q,20); return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
def row(q): x,y=xy(q); return [p for p in range(156) if xy(p)[1]==y and abs(xy(p)[0]-x)==4]
def patch(q,nb):
    if q%20<16: return (q%20//4,q//40)
    s={patch(m,nb) for m in nb[q]}; return s.pop() if len(s)==1 else None
def arrow(z,meta,S,ok,mode):
    v=[]
    for st in('XX','YY'):
        b=np.concatenate([np.unpackbits(z['fin_%d'%i],axis=1)[:,::-1][:,:len(S)] for i,m in enumerate(meta) if m['mode']==mode and m['setting']==st and m['N']==8 and ok(m)]); v.append(1-2*b.mean(0))
    return v[0],v[1],len(b)
R=[]
def add(c,run,lay,lit,S,z,meta,ok,nb):
    x0,y0,n=arrow(z,meta,S,ok,'D'); x1,y1,_=arrow(z,meta,S,ok,'M'); w=np.maximum(np.hypot(x0,y0),1e-3); p=np.hypot(x1,y1); k=p/w; e=np.sqrt(1+k*k)/w/np.sqrt(n)
    t=np.degrees((np.arctan2(y1,x1)-np.arctan2(y0,x0)+np.pi)%(2*np.pi)-np.pi)/8; te=np.degrees(np.hypot(1/w,1/np.maximum(p,1e-3))/np.sqrt(n))/8; L=set(lit); LP={patch(m,nb) for m in lit}-{None}
    for i,q in enumerate(S): R.append(dict(c=c,run=run,lay=lay,q=q,k=k[i],lost=bool(k[i]<.9 and 1-k[i]>3*e[i]),faint=bool(w[i]<5/np.sqrt(n)),on=[m for m in row(q) if m in L],own=None if patch(q,nb) is None else patch(q,nb) in LP,turned=bool(abs(t[i])>=3 and abs(t[i])>3*te[i])))
for c in CH:
    j=json.load(open(A+'reach_run/job_reach_ibm_%s.json'%c)); z=np.load(A+'reach_run/raw_reach_ibm_%s.npz'%c); nb=collections.defaultdict(set)
    for x,y in j['info']['coupling_edges']: nb[x].add(y); nb[y].add(x)
    for i,l in enumerate(j['info']['layouts']): add(c,'reach','around q%d'%l['centre'],l['E'],l['S'],z,j['meta'],lambda m:m['layout']==i,nb)
    j=json.load(open(A+'control_run/job_ibm_%s.json'%c)); z=np.load(A+'control_run/raw_ibm_%s.npz'%c)
    for lay,K,arm,lit in(('39 spread',39,'S',j['E']),('ten',10,'C',j['K10']),('one',1,'C',j['K1'])): add(c,'control',lay,lit,j['S'],z,j['meta'],lambda m:m['arm']==arm and m['K']==K,nb)
    j=json.load(open(A+'deciding_runs/job_distance_ibm_%s.json'%c)); z=np.load(A+'deciding_runs/raw_distance_ibm_%s.npz'%c)
    for l in('ball','spread'): add(c,'distance',l,j['info']['E_'+l],j['info']['S_'+l],z,j['meta'],lambda m:m['layout']==l,nb)
f=lambda V,w='lost':'%d of %d'%(sum(r[w] for r in V),len(V))
def same(V):
    G=collections.defaultdict(lambda:([],[])); [G[r['c'],r['run'],r['q']][0 if r['on'] else 1].append(r) for r in V]; G=[v for v in G.values() if v[0] and v[1]]; a=lambda v:any(r['lost'] for r in v)
    return 'cases %d | lost only with it pulsed %d | only with it not pulsed %d | both %d'%(len(G),sum(a(v[0]) and not a(v[1]) for v in G),sum(a(v[1]) and not a(v[0]) for v in G),sum(a(v[0]) and a(v[1]) for v in G))
print(__doc__)
for t,runs in(('TWO RUNS, 21 and 22 October, six layouts a processor',OLD),('A THIRD RUN, 21 October, two layouts a processor, picked before its losses were worked out',('distance',))):
    V=[r for r in R if r['run'] in runs]; print('\n'+t+'. Readings',len(V),'faint waits kept in',sum(r['faint'] for r in V))
    for c in(None,)+CH: W=[r for r in V if c in(None,r['c'])]; print('  %-9s lost with the row partner pulsed: %s | not pulsed: %s'%(c or 'all',f([r for r in W if r['on']]),f([r for r in W if not r['on']])))
    print('  same qubit, same run:',same(V))
    for o in(True,False):
        for b in(True,False): W=[r for r in V if r['own'] is o and bool(r['on'])==b]; print('  own patch %s, row partner %s: turned %s | lost %s'%('pulsed' if o else 'dark  ','pulsed' if b else 'dark  ',f(W,'turned'),f(W)))
V=[r for r in R if r['run']=='distance' and r['lay']=='ball' and r['on']]; print('  the layout in it that was new: lost with the row partner pulsed',f(V))
print('  by name, kept:',' | '.join('%s q%d %.3f'%(r['c'],r['q'],r['k']) for r in sorted(V,key=lambda r:r['k']) if r['lost']))
print('\nPITCH GAP between the neighbor and its pulsed row partner, two runs')
for c in('fez','marrakesh'):
    g=lambda r:min(1000*abs(T[c][str(m)]-T[c][str(r['q'])]) for m in r['on'])
    for lo,hi in((0,5),(5,99)): print('  %-9s %s MHz: lost %s'%(c,'under 5' if lo==0 else '5 or more',f([r for r in R if r['run'] in OLD and r['c']==c and r['on'] and lo<=g(r)<hi])))
print('\nBY NAME, two runs: kept with the row partner pulsed, and not pulsed')
for c,q in(('kingston',81),('marrakesh',96),('marrakesh',56)):
    W=[r for r in R if r['run'] in OLD and r['c']==c and r['q']==q]; print('  %s q%d by %s: pulsed %s | not pulsed %s'%(c,q,sorted({'q%d'%m for r in W for m in r['on']}),' '.join('%.2f'%r['k'] for r in W if r['on']),' '.join('%.2f'%r['k'] for r in W if not r['on'])))
W=[r for r in R if r['run'] in OLD and r['lost'] and not r['on']]; print('  lost with no row partner pulsed:',' | '.join('%s q%d %.2f'%(r['c'],r['q'],r['k']) for r in W))
Q={(r['c'],r['q']) for r in R if r['run'] in OLD and r['on']}; X={(r['c'],r['q']) for r in R if r['run'] in OLD and r['on'] and r['lost']}; print('  qubits that had it pulsed at least once %d, of them lost at least once %d'%(len(Q),len(X)))
print('\nTHE NAMES FROM 30 DAYS, same 39-qubit pattern: is the row partner in it?'); tx=open(NAMES).read()
for c in('kingston','marrakesh'):
    s=tx[re.search(r'(?im)^.*\b%s\b'%c,tx).start():]; o=s.find('marrakesh') if c=='kingston' else -1; s=s[:o] if o>0 else s; N=[]
    for m in re.finditer(r'q(\d+)\s+kept (\d\.\d+) at 4',s):
        if float(m[2])<.95 and int(m[1]) not in N: N.append(int(m[1]))
    E=set(json.load(open(A+'control_run/job_ibm_%s.json'%c))['E']); S=[r for r in R if r['c']==c and r['lay']=='39 spread']; y=[q for q in N if set(row(q))&E]
    w=[q for q in N if c=='marrakesh' and q==17]; M=[q for q in N if q not in w]; print('  %s, without the one too faint to trust (%s): %d of %d names have it'%(c,['q%d'%q for q in w],len([q for q in M if q in y]),len(M)))
    print('  %s: %d of %d names have it, against %d of all %d neighbors | without: %s'%(c,len(y),len(N),sum(bool(r['on']) for r in S),len(S),['q%d'%q for q in N if q not in y]))
print('\nHOW CLOSE THE PITCHES OF ROW PAIRS ARE, all pairs four over in a row')
for c in('fez','marrakesh'):
    g=[1000*abs(T[c][str(q)]-T[c][str(m)]) for q in range(156) for m in row(q) if m<q]; print('  %s: %d of %d within 10 MHz, widest %.1f'%(c,sum(x<10 for x in g),len(g),max(g)))
print('  marrakesh q9 kept:',' '.join('%s %s %.2f;'%(r['run'],r['lay'],r['k']) for r in R if r['c']=='marrakesh' and r['q']==9))
