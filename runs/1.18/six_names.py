# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""The six dark neighbors that pass 3 degrees and three errors in layouts run once. 2 January 2027, defined after seeing the data.
For each: is the next qubit along its row pulsed (four places over in a row of 16, or the next one along for the qubits between rows), and is a tone within 10 MHz pulsed in another patch? Beside them, every other dark neighbor in the same layouts."""
import json,sys,collections
src=open('both_ways_1_18.py').read(); src=src[:src.index("\nfor w in TAB:\n")]; exec(src.replace('print(__doc__); ',''))
T=json.load(open(sys.argv[2])); print('tones.json keys:',list(T));
def tone(c,q):
    d=T.get(c) or T.get('ibm_'+c)
    if d is None: return None
    d=d.get('tones',d) if isinstance(d,dict) else d
    x=d.get(str(q)) if isinstance(d,dict) else d[q]
    return None if x is None else (x/1e6 if x>1e6 else x*1e3 if x<100 else x)
def along(q):
    r=q%20
    if r>=16: return [p for p in(q-1,q+1) if 0<=p<156 and p//20==q//20 and p%20>=16]
    return [p for p in(q-4,q+4) if 0<=p<156 and p//20==q//20 and p%20<16]
SIX={('aachen',19),('marrakesh',33),('marrakesh',39),('marrakesh',133),('pittsburgh',57),('pittsburgh',113)}
tab2=collections.defaultdict(lambda:[0,0]); ex=collections.defaultdict(list)
for w in('cubic','bend'):
    print('\n'+w)
    for (c,l,q),v in sorted(count(TAB[w],True)[False,False]):
        P=LAY[c,l][2]; a=[p for p in along(q) if p in P]; t=tone(c,q); n=sorted((abs(tone(c,p)-t),p) for p in P if tone(c,p) is not None) if t is not None else []
        hit=both(v); near=('tones not published' if t is None else 'nearest tone pulsed q%d, %.1f MHz'%(n[0][1],n[0][0]))
        tab2[w,c,bool(a)][1]+=1; tab2[w,c,bool(a)][0]+=hit
        if t is not None: tab2[w,c+' tone within 10',n[0][0]<=10][1]+=1; tab2[w,c+' tone within 10',n[0][0]<=10][0]+=hit
        if hit or (c,q) in SIX: print('  %s q%d layout %d: %.1f (%.1f), signal after last pulse %.2f | along the row pulsed: %s (looked at %s) | %s'%(c,q,l,v[0][0],v[0][1],v[0][2],a or 'none',along(q),near))
print('\nturned (3 degrees and three errors) of all dark neighbors in layouts run once')
for k,x in sorted(tab2.items(),key=str): print('  ',k,'%d of %d'%tuple(x))
print('\nmarrakesh layout 4, every dark neighbor: the one along the row if pulsed, its tone gap, and every pulsed tone within 10 MHz')
for w in('cubic','bend'):
    print(' '+w)
    for (c,l,q),v in sorted(count(TAB[w],True)[False,False]):
        if c=='marrakesh':
            P=LAY[c,l][2]; g={p:abs(tone(c,p)-tone(c,q)) for p in P}
            print('  q%d %.1f (%.1f) left %.2f%s | along the row: %s | within 10 MHz: %s'%(q,v[0][0],v[0][1],v[0][2],' TURNED' if both(v) else '',['q%d %.1f MHz'%(p,g[p]) for p in along(q) if p in P] or 'none',['q%d %.1f'%(p,g[p]) for p in sorted(g,key=g.get) if g[p]<=10] or 'none'))
print("\nAN ASSUMPTION, aachen and pittsburgh read with fez's tones: nearest pulsed tone in MHz")
for (c,l,q) in sorted({k for w in('cubic','bend') for k,v in count(TAB[w],True)[False,False] if both(v) and k[0]!='marrakesh'}):
    g=sorted((abs(tone('fez',p)-tone('fez',q)),p) for p in LAY[c,l][2]); print('  %s q%d: '%(c,q)+', '.join('q%d %.1f'%(p,x) for x,p in g[:3])+' | pulsed: %s'%LAY[c,l][2])
for c,l in(('aachen',3),('pittsburgh',5)):
    for w in('cubic','bend'):
        n=[0,0,0,0]
        for (cc,ll,q),v in count(TAB[w],True)[False,False]:
            if (cc,ll)==(c,l): k=min(abs(tone('fez',p)-tone('fez',q)) for p in LAY[c,l][2])<=10; n[2*(not k)+1]+=1; n[2*(not k)]+=both(v)
        print('  %s %s: turned %d of %d with a fez tone within 10 MHz pulsed, %d of %d without'%((c,w)+tuple(n)))
