# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Neighbors far off in tone from the one pulsed qubit in their patch, against what the same pulsed qubit does to its closer neighbors. 2 January 2027, defined after seeing the data.
The size is set by the pulsed qubit's own neighbors under 350 MHz away (middle of turn x gap^power), then carried out to the far neighbor at powers 2, 1.6 and 1. Every far pair is counted, 400 MHz or more apart.
Needs gap_power.py beside it, numpy, tones.json (argument 1) and reach_run.zip (argument 2)."""
import sys,collections
src=open(__file__.replace('far_pairs.py','gap_power.py')).read(); exec(src[:src.index('\nG=np.arange')].split('"""',2)[2])
print(__doc__); P=collections.defaultdict(dict); CH=('fez','marrakesh','kingston')
for c in CH:
    A=[r for r in R if r['c']==c and r['gap'] is not None]
    for m in sorted({r['own'][0] for r in A}):
        B=[r for r in A if r['own'][0]==m]; by=collections.defaultdict(list)
        for r in B: by[r['q']].append(r)
        near=[q for q in by if by[q][0]['gap']<350]
        for q in by:
            v=by[q]; g=v[0]['gap']
            if g<400 or not near: continue
            t=np.median([r['t'] for r in v]); e=np.median([r['e'] for r in v])/len(v)**.5
            ex={p:np.median([np.median([r['t'] for r in by[n]])*(by[n][0]['gap']/g)**p for n in near]) for p in (2,1.6,1)}
            top=max(np.median([r['t'] for r in by[n]])*(by[n][0]['gap']/g)**2 for n in near)
            P[q,m][c]=dict(top=top,g=g,t=t,e=e,n=len(v),ex=ex,near=len(near),runs=[(r['run'],round(r['t'],1)) for r in v],over={p:t-ex[p]>3*e and t>=1 for p in ex})
print('\nfar pairs',len(P),'| on all three processors',sum(len(v)==3 for v in P.values()))
for p in (2,1.6,1): print('  over by three errors and turned 1 degree or more, power %s:'%p,{k:[('q%d by q%d'%a) for a,v in sorted(P.items()) if len(v)==3 and sum(x['over'][p] for x in v.values())==k] for k in (3,2,1)})
print('\nevery far pair, turn a pulse (error) and what is expected at powers 2 / 1.6 / 1')
for a,v in sorted(P.items(),key=lambda x:-min(d['t'] for d in x[1].values())):
    print('  q%d by q%d'%a,'| '.join('%s %d MHz: %.2f (%.2f) against %.2f / %.2f / %.2f, from %d near neighbors'%(c,d['g'],d['t'],d['e'],d['ex'][2],d['ex'][1.6],d['ex'][1],d['near']) for c,d in v.items()))
print('\na harder test, power 2: the far turn against the closer neighbor that calls for the most, not the middle one')
for a,v in sorted(P.items()):
    if len(v)==3 and sum(x['over'][2] for x in v.values())==3: print('  q%d by q%d'%a,'| '.join('%s %.2f (%.2f) against %.2f, %s'%(c,d['t'],d['e'],d['top'],'over by three errors' if d['t']-d['top']>3*d['e'] else 'not over by three errors') for c,d in v.items()))
print('\nthe same four neighbors with nothing pulsed in their own patch and a qubit within 10 MHz of their tone pulsed in another patch')
for q,m in ((28,11),(30,11),(34,33),(19,33)):
    v=[r for r in R if r['q']==q and not r['own'] and r['near']]
    print('  q%d:'%q,len(v),'readings'+('' if v else ', so nothing here tells them apart'))
    for r in v: print('     %s, %s: %.2f (%.2f) | near in tone: %s | with q%d pulsed it was %.2f'%(r['c'],r['run'],r['t'],r['e'],', '.join('q%d %.0f MHz'%(x,abs(g)) for x,g in r['near']),m,P[q,m][r['c']]['t']))
print('\nrun by run');
for a in ((28,11),(30,11),(34,33),(19,33)): print('  q%d by q%d'%a,{c:d['runs'] for c,d in P[a].items()})
