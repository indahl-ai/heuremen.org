# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Which patch do the 12 qubits between patches belong to: the one above or the one below? 2 January 2027, defined after seeing the data.
The 12 are q36 to q39, q76 to q79 and q116 to q119. Each is wired to one qubit in the patch above it and one in the patch below. Turned means more than 1 degree a pulse and more than three errors, at eight pulses against an equal wait in the same job.
With the 12 joined above, a patch is ten qubits, and nine in the bottom four: 156 in all. Near tone: a qubit pulsed in another patch, eight links away or less, within 10 MHz. Kingston is read with fez's tones, an assumption.
python3 patch_of_ten.py tones.json reach_run.zip, with gap_power.py beside it. Needs numpy."""
import sys,os,collections
DOC=__doc__; src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gap_power.py')).read(); src=src[:src.index('\nG=np.arange')].split('"""',2)[2]; a='R.append(dict(c=c,'; assert src.count(a)==1
exec(src.replace(a,'R.append(dict(lit=list(lit),c=c,')); print(DOC)
tone={c:{int(k):1000*v for k,v in T['fez' if c=='kingston' else c].items()} for c in ('fez','marrakesh','kingston')}
def hop(a):
    d={a:0}; line=[a]
    for u in line:
        for v in nb[u]:
            if v not in d: d[v]=d[u]+1; line.append(v)
    return d
link={q:hop(q) for q in range(156)}; twelve=[q for q in range(156) if q%40>=36]
up={q:((q%20//4 if q%20<16 else q%20-16),q//40) for q in range(156)}; down={q:(up[q][0],up[q][1]+1) for q in twelve}; below={**up,**down}; alone={**up,**{q:('none',q) for q in twelve}}
assert all({up[m] for m in nb[q]}=={up[q],down[q]} for q in twelve)
turned=lambda r:abs(r['t'])>1 and abs(r['t'])>3*r['e']
of=lambda v:'%d of %d'%(sum(map(turned,v)),len(v)); mates=lambda r,P:[m for m in r['lit'] if P[m]==P[r['q']]]
print('patch sizes with the 12 joined above:',dict(collections.Counter(collections.Counter(up.values()).values())))
def side(r):
    u=any(up[m]==up[r['q']] for m in r['lit']); d=any(up[m]==down[r['q']] for m in r['lit']); return 'both' if u and d else 'only above' if u else 'only below' if d else 'neither'
B=[r for r in R if r['q'] in twelve]; close=lambda r,P:min([abs(tone[r['c']][m]-tone[r['c']][r['q']]) for m in r['lit'] if up[m]==P[r['q']]] or [9e9])
print('\n1. THE 12, by which of their two patches had a qubit pulsed')
for k in ('only above','only below','both','neither'):
    v=[r for r in B if side(r)==k]; P=down if k=='only below' else up
    print('%s: turned %s | %s | wired straight to a pulsed qubit there %d, tone within 110 MHz there %d, of those turned %d'%(k,of(v),', '.join(c+' '+of([r for r in v if r['c']==c]) for c in tone),sum(any(link[r['q']][m]==1 and up[m]==P[r['q']] for m in r['lit']) for r in v),sum(close(r,P)<=110 for r in v),sum(turned(r) for r in v if close(r,P)<=110)))
print('by name, only above / only below / both / neither:','; '.join('q%d %s'%(q,' / '.join(of([r for r in B if r['q']==q and side(r)==k]) for k in ('only above','only below','both','neither'))) for q in twelve))
nm=lambda ks:sorted({r['q'] for r in B if side(r) in ks and turned(r)}); print('names that turned with the patch below dark:',len(nm(('only above','neither'))),nm(('only above','neither')),'| with the patch above dark:',len(nm(('only below','neither'))))
two=[q for q in twelve if {'only above','only below'}<={side(r) for r in B if r['q']==q}]; print('read both ways:',two,'only above',of([r for r in B if r['q'] in two and side(r)=='only above']),', only below',of([r for r in B if r['q'] in two and side(r)=='only below']))
print('\n2. OWN PATCH DARK, AND A QUBIT PULSED ONE LINK AWAY: past 1 degree, and turned')
for s,P in (('the 12 in no patch',alone),('the 12 joined above',up),('the 12 joined below',below)):
    v=[r for r in R if not mates(r,P) and any(link[r['q']][m]==1 for m in r['lit'])]; print('%s: %d of %d past 1 degree, %d of them on the 12; turned %d, %s'%(s,sum(abs(r['t'])>1 for r in v),len(v),sum(abs(r['t'])>1 and r['q'] in twelve for r in v),sum(map(turned,v)),[(r['c'],r['run'],'q%d'%r['q'],round(r['t'],1)) for r in v if turned(r) and r['q'] not in twelve]))
print('\n3. RANK OF THE SIZE OF THE TURN WITH THE CLOSEST TONE PULSED IN THAT PATCH (minus: a closer tone, a bigger turn)')
rank=lambda v:np.array([sum(y<x for y in v)+(sum(y==x for y in v)-1)/2 for x in v])
for s,P in (('above',up),('below',down)):
    for lab,f in (('every reading',lambda r:True),('both patches lit',lambda r:side(r)=='both')): print('%s, %s: '%(s,lab)+', '.join('%s %.2f (%d readings)'%(c,np.corrcoef(rank([close(r,P) for r in v]),rank([abs(r['t']) for r in v]))[0,1],len(v)) for c in tone for v in [[r for r in B if r['c']==c and close(r,P)<9e8 and f(r)]]))
print('\n4. EVERY QUBIT, PATCHES OF TEN AND NINE')
L=[r for r in R if mates(r,up)]; K=[r for r in R if not mates(r,up)]; far=lambda r:any(abs(tone[r['c']][m]-tone[r['c']][r['q']])<10 for m in r['lit'])
print('own patch lit: turned %s; own patch dark: turned %s'%(of(L),of(K))); print('own patch dark, a tone within 10 MHz pulsed somewhere on the chip: %s; no tone that close: %s'%(of([r for r in K if far(r)]),of([r for r in K if not far(r)])))
j=[r for r in R if r['q']%40 in (16,17,18,19)]; print('the 16 that join the two rows inside a patch: lit %s, dark %s'%(of([r for r in j if mates(r,up)]),of([r for r in j if not mates(r,up)])))
for s,P in (('joined above',up),('joined below',below)):
    print('closest two tones inside a patch, %s: '%s+', '.join('%s %.0f MHz'%(c,min(abs(tone[c][a]-tone[c][b]) for a in range(156) for b in range(a) if P[a]==P[b])) for c in ('fez','marrakesh')))
print('\n5. THE LOSS COUNT OF 1.40 WITH PATCHES OF TEN AND NINE, all 156 in')
o=collections.defaultdict(list)
for r in R:
    m_=mates(r,up); n_=any(m not in m_ and abs(tone[r['c']][m]-tone[r['c']][r['q']])<=10 and link[r['q']][m]<=8 for m in r['lit']); o[len(m_)>1,n_].append(-np.log(max(r['p'],1e-9)/r['w'])/8>3*np.radians(r['e']))
for k in ((False,True),(False,False),(True,True),(True,False)): print('%s pulsed in the patch, %s: lost clearly %d of %s'%('two or more' if k[0] else 'at most one','near tone' if k[1] else 'no near tone',sum(o[k]),format(len(o[k]),',')))
print('\n6. WHAT EIGHT PULSES ALONE CAN HIDE. A turn near 45 degrees a pulse, or a multiple of it, comes round after eight pulses and reads as none. The 39-qubit layouts also have two and four pulses, which undo that. The rest have eight only.')
t8=lambda r:abs(r['t8'])>1 and abs(r['t8'])>3*r['e']; s_=[r for r in R if r['short']]; h_=[r for r in s_ if turned(r) and not t8(r)]
print('readings with two and four pulses too: %d of %s, all with their own patch lit: %s'%(len(s_),format(len(R),','),all(mates(r,up) for r in s_)))
print('of those, turned: %d; seen with eight pulses alone: %d; hidden: %d, %s'%(sum(map(turned,s_)),sum(turned(r) and t8(r) for r in s_),len(h_),', '.join('%s q%d %.1f a pulse, error %.1f'%(r['c'],r['q'],abs(r['t']),r['e']) for r in h_)))
print('of the 12 among them: turned %d, hidden %d, largest turn %.1f'%(sum(turned(r) for r in s_ if r['q'] in twelve),sum(r['q'] in twelve for r in h_),max(abs(r['t']) for r in s_ if r['q'] in twelve and turned(r))))
