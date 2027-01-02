# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Second half of near_tone.py: signal lost as the outcome, the tone gap where tones are published, and the seven kingston names of 7 October. 2 January 2027, after seeing the data."""
import contextlib,io
from near_tone import *
np.set_printoptions(legacy='1.25')
print(__doc__); R=load(); A=[x for x in R if x['row'] and x['across']==4]; f=lambda V,k='lost':'%d of %d'%(sum(x[k] for x in V),len(V)); n=lambda V:len({(x['c'],x['q']) for x in V})
B=[x for x in R if x not in A]; print('next along the row: turned %s, lost %s | every other place: turned %s, lost %s'%(f(A,'up'),f(A),f(B,'up'),f(B)))

r=np.random.default_rng(1); g=collections.defaultdict(list); [g[x['c'],x['lay']].append(x) for x in R]; isA={id(x) for x in A}
for k in('up','lost'):
    z=[sum(sum(np.array([x[k] for x in V])[r.permutation(len(V))[:sum(id(x) in isA for x in V)]]) for V in g.values()) for _ in range(4000)]; print('  ',k,'seen',sum(x[k] for x in A),'| shuffled within layouts: middle %d, most %d'%(np.median(z),max(z)))
L=[x for x in A if x['lost']]; N=[x for x in A if not x['lost']]; print('next along the row, turned: where signal was lost %s, where it was not %s'%(f(L,'up'),f(N,'up')),[(x['c'],x['q'],round(x['kept'],2),round(x['ke'],2)) for x in N if x['up']])
print('\ngap, next along the row, fez and marrakesh (published tones), then kingston on fez tones')
for nm,V in(('fez and marrakesh',[x for x in A if x['c']!='kingston']),('kingston',[x for x in A if x['c']=='kingston'])):
    for lo,hi in((0,5),(5,10)): W=[x for x in V if lo<=x['gap']<hi]; print('  %s, %d to %d MHz: turned %s, lost %s, names %d'%(nm,lo,hi,f(W,'up'),f(W),n(W)))
    M=[dict(x,up=x['lost']) for x in V]; print('  ',nm,'with signal lost as the outcome, by names:');
    for k in('gap','right','col','df','adf','T1','err','wait','lit'): s=score(M,k); print('      %-6s lost middle %.2f, not %.2f | score %.2f, chance %.3f | names %d and %d'%(k,s[2],s[3],s[0],s[1],s[4],s[5]))
print('\npartner to the left or right, next along the row'); [print('  ',s,c,'turned %s, lost %s'%(f(W,'up'),f(W))) for c in P for s,W in(('left',[x for x in A if x['c']==c and x['right']<0]),('right',[x for x in A if x['c']==c and x['right']>0]))]
print('\nsame place on all three chips: turn and kept'); by=collections.defaultdict(dict)
for x in A:
    if x['lay']!='dose10': by[x['lay'],x['q'],x['x']][x['c']]=x
for (l,q,p),d in sorted(by.items(),key=lambda a:(a[0][1],a[0][0])):
    if any(y['lost'] or y['up'] for y in d.values()): print('  q%d by q%d, %s: '%(q,p,l)+' | '.join('%s %.1f MHz, %.1f (%.1f), kept %.2f'%(c,y['gap'],y['turn'],y['e'],y['kept']) for c,y in d.items()))
with contextlib.redirect_stdout(io.StringIO()):
    from dark_twelve_1_18 import one
    import link_1_62 as LK
print('\nkingston, 7 October, nine runs: neighbors with the next one along the row pulsed and their own patch of ten dark')
O=[one('kingston',r) for r in(1191,1192,1193,1201,1202,1203,1291,1292,1293)]; S=[LK.angles('kingston',r) for r in(1191,1192,1193)]; p=O[0][1]
for q in O[0][0]:
    if q in p or any(home(x)==home(q) for x in p): continue
    st=4 if q%20<16 else 1; C=[x for x in(q-st,q+st) if x in p and xy(x)[1]==xy(q)[1]]
    for x in C:
        v=[o[2](q)[:2] for o in O]; w=np.array([1/e**2 for _,e in v]); a=np.array([t for t,_ in v]); K=[abs(s[2]['K9'][s[0].index(q)])/abs(s[2].get('D09',s[2].get('D9'))[s[0].index(q)]) for s in S]; ke=[np.hypot(s[3]['K9'][s[0].index(q)]/abs(s[2]['K9'][s[0].index(q)]),s[3].get('D09',s[3].get('D9'))[s[0].index(q)]/abs(s[2].get('D09',s[2].get('D9'))[s[0].index(q)])) for s in S]
        print('  q%d by q%d: %s, row %d col %d, gap %.1f MHz on fez tones, lit tone %s | turn %.2f (%.2f) | kept after nine pulses %s, errors %s'%(q,x,'right' if x>q else 'left',q//20,xy(q)[0],abs(tone('kingston',x)-tone('kingston',q)),'higher' if tone('kingston',x)>tone('kingston',q) else 'lower',(w*a).sum()/w.sum(),1/np.sqrt(w.sum()),[round(float(k),2) for k in K],[round(float(k),2) for k in ke]))
