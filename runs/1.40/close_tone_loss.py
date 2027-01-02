# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Which neighbors lose signal: those that turn most, or those with a near-matching tone pulsed in another patch? 2 January 2027, defined after seeing the data.
Loss a pulse is -ln(signal after eight pulses over signal after an equal wait) / 8. Clear means past three errors, the error from the shots. Every neighbor with at most one pulsed qubit in its own patch is in.
Near tone: a qubit pulsed in another patch, eight links away or less, within 10 MHz. Kingston is read with fez's tones, an assumption.
python3 close_tone_loss.py tones.json reach_run.zip, with gap_power.py beside it. Needs numpy. Ranges: 95%, percentile, names redrawn, seeds 1 and 2."""
import sys,os,collections
D=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(D,'gap_power.py')).read(); DOC=__doc__
src=src[:src.index('\nG=np.arange')].split('"""',2)[2]; a='R.append(dict(c=c,'; assert src.count(a)==1
exec(src.replace(a,'R.append(dict(lit=list(lit),c=c,')); print(DOC)
TN={c:{int(k):1000*v for k,v in T['fez' if c=='kingston' else c].items()} for c in ('fez','marrakesh','kingston')}
def hop(a):
    d={a:0}; Q=[a]
    for u in Q:
        for v in nb[u]:
            if v not in d: d[v]=d[u]+1; Q.append(v)
    return d
H={q:hop(q) for q in range(156)}
A=[]
for r in R:
    if r['none'] or len(r['own'])>1: continue
    t=TN[r['c']]; r['loss']=-np.log(max(r['p'],1e-9)/r['w'])/8; r['le']=np.radians(r['e']); r['far']=sorted((abs(t[r['q']]-t[m]),H[r['q']][m],m) for m in r['lit'] if m not in r['own'])
    r['clear']=r['loss']>3*r['le']; r['gain']=r['loss']<-3*r['le']; A.append(r)
near=lambda r,g=10,h=8:any(x<=g and d<=h for x,d,_ in r['far'])
say=lambda v:'%d of %d readings, %d of %d names'%(sum(r['clear'] for r in v),len(v),len({(r['c'],r['q']) for r in v if r['clear']}),len({(r['c'],r['q']) for r in v}))
print('1. THE READINGS THAT TURNED PAST 10 DEGREES, one pulsed in the patch')
for c in ('marrakesh','kingston','fez'):
    V=[r for r in A if r['c']==c and len(r['own'])==1]; b=[r for r in V if abs(r['t'])>10]; s=[r for r in V if abs(r['t'])<1]
    if not b: print('  ',c,'none'); continue
    o=[]
    for sd in (1,2):
        g=np.random.default_rng(sd); f=lambda v:np.median([v[i]['loss'] for i in g.integers(0,len(v),len(v))]); o.append('%.4f to %.4f'%tuple(np.quantile([f(b)-f(s) for _ in range(2000)],[.025,.975])))
    print('   %s: %d readings, loss %.4f against %.4f under 1 degree, difference %.4f'%(c,len(b),np.median([r['loss'] for r in b]),np.median([r['loss'] for r in s]),np.median([r['loss'] for r in b])-np.median([r['loss'] for r in s])),o,'| clear:',[('q%d'%r['q'],r['run'],round(r['loss'],3),'near tone' if near(r) else 'no near tone') for r in b if r['clear']])
print('\n2. CLEAR LOSSES, all',len(A),'readings; clear gains:',sum(r['gain'] for r in A))
for g,h in ((10,8),(5,8),(20,8),(10,4),(10,99)): print('   within %d MHz and %d links: with %s | without %s'%(g,h,say([r for r in A if near(r,g,h)]),say([r for r in A if not near(r,g,h)])))
for c in TN: print('  ',c,'with',say([r for r in A if r['c']==c and near(r)]),'| without',say([r for r in A if r['c']==c and not near(r)]))
print('   the clear losses without one:',[(r['c'],'q%d'%r['q'],r['run'],round(r['loss'],3)) for r in A if r['clear'] and not near(r)])
print('   by the nearest tone pulsed in another patch within eight links:')
best=lambda r:min([x for x,d,_ in r['far'] if d<=8],default=9e9)
for lo,hi in ((0,2.5),(2.5,5),(5,10),(10,20),(20,50),(50,9e8),(9e8,9e10)): v=[r for r in A if lo<=best(r)<hi]; print('     %s MHz: %s'%('%g to %g'%(lo,hi) if hi<1e3 else '50 and more' if hi<1e9 else 'nothing pulsed that close, no',say(v) if v else 'none'))
print('\n3. IS IT JUST BEING CLOSER TO THE LIGHT? same distance to the nearest qubit pulsed in another patch')
for lo,hi in ((1,2),(3,4),(5,6),(7,8)):
    v=[r for r in A if r['far'] and lo<=min(d for _,d,_ in r['far'])<=hi]; print('   %d to %d links: with %s | without %s'%(lo,hi,say([r for r in v if near(r)]),say([r for r in v if not near(r)])))
print('\n4. THE SAME NEIGHBOR BOTH WAYS, middle loss with a near tone pulsed less middle loss without')
W=collections.defaultdict(lambda:([],[])); [W[r['c'],r['q']][near(r)].append(r['loss']) for r in A]; W={k:np.median(v[1])-np.median(v[0]) for k,v in W.items() if v[0] and v[1]}
x=np.array(list(W.values())); ci=[np.quantile([np.median(np.random.default_rng([s,i]).choice(x,len(x))) for i in range(2000)],[.025,.975]).round(4).tolist() for s in (1,2)]
print('   %d names, %d lose more with it and %d less, middle %.4f'%(len(x),(x>0).sum(),(x<0).sum(),np.median(x)),ci)
print('   the largest:',[(k[0],'q%d'%k[1],round(v,3)) for k,v in sorted(W.items(),key=lambda z:-z[1])[:12]])
S=collections.defaultdict(list); [S[r['c'],r['q']].append(r) for r in A if r['clear']]
print('\n5. EVERY CLEAR LOSS BY NAME')
for k,v in sorted(S.items()): print('   %s q%d:'%k,'; '.join('%s %.3f (%.3f), turn %.1f, %s'%(r['run'],r['loss'],r['le'],r['t'],', '.join('q%d %.1f MHz %d links'%(m,g,d) for g,d,m in r['far'] if g<=10 and d<=8) or 'none near') for r in v))
print('\n6. DOES THE SIZE OF THE TURN MATTER TOO? one pulsed in the patch, or none')
for own in (1,0):
    for lo,hi in ((0,1),(1,3),(3,10),(10,999)):
        v=[r for r in A if len(r['own'])==own and lo<=abs(r['t'])<hi]
        if v: print('   %s, turn %s: with %s | without %s'%('one pulsed in the patch' if own else 'own patch dark','%d to %d degrees'%(lo,hi) if hi<999 else 'past 10 degrees',say([r for r in v if near(r)]),say([r for r in v if not near(r)])))
g=[r for r in A if r['gain']]; print('   the clear gain:',[(r['c'],'q%d'%r['q'],r['run'],round(r['loss'],4),round(r['le'],4),round(r['t'],1)) for r in g])
def draw(v,n,B=4000,s=1):
    G=np.random.default_rng(s); c=np.array([r['clear'] for r in v]); return np.array([c[G.choice(len(c),n,replace=False)].sum() for _ in range(B)])
V=[r for r in A if len(r['own'])==1 and near(r)]; b=[r for r in V if abs(r['t'])>10]; k=sum(r['clear'] for r in b)
print('   among the %d with one pulsed in the patch and a near tone: %d of the %d past 10 degrees are clear; picking %d at random gives that many or more in %.3f and %.3f of draws (two seeds)'%(len(V),k,len(b),len(b),*[(draw(V,len(b),s=s)>=k).mean() for s in (1,2)]))
print('\n7. WHAT THE COUNT ABOVE LEFT OUT')
B=[]
for r in R:
    if not r['none'] and len(r['own'])<=1: continue
    t=TN[r['c']]; r['loss']=-np.log(max(r['p'],1e-9)/r['w'])/8; r['le']=np.radians(r['e']); r['far']=sorted((abs(t[r['q']]-t[m]),H[r['q']][m],m) for m in r['lit'] if m not in r['own']); r['clear']=r['loss']>3*r['le']; B.append(r)
for w,f in (('two or more pulsed in the patch',lambda r:not r['none']),('qubits between patches',lambda r:r['none'])):
    v=[r for r in B if f(r)]; print('   %s: with a near tone %s | without %s'%(w,say([r for r in v if near(r)]),say([r for r in v if not near(r)])))
print('\n8. CHANCE: the tones dealt out again at random among the qubits of each processor, 200 deals, same losses, own patch kept')
ALL=[]
for s in (1,2):
    g=np.random.default_rng(s); o=[]
    for _ in range(200):
        P={}
        for c in TN: k=sorted(TN[c]); P[c]=dict(zip(k,g.permutation([TN[c][q] for q in k])))
        h=[any(abs(P[r['c']][r['q']]-P[r['c']][m])<=10 and d<=8 for _,d,m in r['far']) for r in A]; c=np.array([r['clear'] for r in A]); h=np.array(h); o.append(c[h].sum()/c.sum())
    ALL+=o
    print('   seed %d: share of the %d clear losses that have a near tone, middle %.2f, largest %.2f; seen %.2f'%(s,c.sum(),np.median(o),max(o),sum(r['clear'] and near(r) for r in A)/c.sum()))
print('\n9. CLEAR LOSSES WITH NO NEAR TONE AND TWO OR MORE PULSED IN THE PATCH')
for r in sorted((r for r in B if r['clear'] and not near(r) and not r['none']),key=lambda r:-r['loss']):
    t=TN[r['c']]; print('   %s q%d, %s: loss %.3f (%.3f), turn %.1f, pulsed in the patch: %s | nearest outside: %s'%(r['c'],r['q'],r['run'],r['loss'],r['le'],r['t'],', '.join('q%d %.0f MHz %d links'%(m,abs(t[r['q']]-t[m]),H[r['q']][m]) for m in r['own']),', '.join('q%d %.1f MHz %d links'%(m,g,d) for g,d,m in r['far'][:2])))
v=[r for r in B if not r['none'] and not near(r)]; t_=lambda r:min(abs(TN[r['c']][r['q']]-TN[r['c']][m]) for m in r['own'])
for lo,hi in ((0,90),(90,200),(200,999)): print('   no near tone outside, nearest tone inside the patch %d to %d MHz: %s'%(lo,hi,say([r for r in v if lo<=t_(r)<hi])))
v=[r for r in A if len(r['own'])==1 and not near(r)]
for lo,hi in ((0,90),(90,200),(200,999)): print('   the same with exactly one pulsed in the patch, %d to %d MHz: %s'%(lo,hi,say([r for r in v if lo<=t_(r)<hi])))
print('   turned past 10 degrees, no near tone: two or more pulsed',say([r for r in B if not r['none'] and not near(r) and abs(r['t'])>10]),'| one pulsed',say([r for r in v if abs(r['t'])>10]))
v=[r for r in A if not r['own'] and near(r,10,6) and abs(r['t'])>1 and abs(r['t'])>3*r['e']]
print('\n10. THE TURNS ACROSS A PATCH EDGE IN FINDING 1.18: %d, of which %d are clear losses here; the rest:'%(len(v),sum(r['clear'] for r in v)),[(r['c'],'q%d'%r['q'],r['run'],'loss %.4f, error %.4f, %.1f errors from zero'%(r['loss'],r['le'],r['loss']/r['le'])) for r in v if not r['clear']])
b=[r for r in A if abs(r['t'])>10 and not near(r)]; print('    turned past 10 degrees with no near tone, at most one pulsed in the patch: %d, clear losses %d'%(len(b),sum(r['clear'] for r in b)))
print('    in percent, both seeds, %d deals: seen %.0f%%, by chance %.0f%% in the middle and %.0f%% at most'%(len(ALL),100*sum(r['clear'] and near(r) for r in A)/sum(r['clear'] for r in A),100*np.median(ALL),100*max(ALL)))
v=[r for r in B if r['none']]; print('    qubits between patches, all together:',say(v))
