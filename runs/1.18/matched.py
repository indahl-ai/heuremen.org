# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""One neighbor, two pulsed qubits matched in wiring, distance and readout tone. One is in the neighbor's patch, the other is not. Does the turn care? Defined after the data, 30 December 2026. Every qubit in.
Matched = the same number of links from the neighbor, the same distance on the plan, and tone gaps to the neighbor within 20 MHz of each other, on fez's plan and on marrakesh's. The inside gap is 100 MHz at most.
Inside = a run with the inside qubit pulsed and the outside one not. Outside = a run with the outside one pulsed and nothing pulsed in the neighbor's patch. Turned = 3 degrees a pulse or more, and past three errors. A reading counts once.
Tones: see tones.py. Kingston is read with fez's tones, an assumption, so it is printed apart."""
import itertools,collections,numpy as np
from tones import *
G=[q for q in range(156) if q%20<16]; LK=[links(edges,[q])[0] for q in range(156)]; CH=('fez','marrakesh','kingston'); nm=lambda c:c.replace('ibm_','')
def alike(c,x,a,b): ga,gb=abs(F[c,x]-F[c,a]),abs(F[c,x]-F[c,b]); return LK[x][a]==LK[x][b] and abs(DD[x,a]-DD[x,b])<1e-6 and abs(ga-gb)<=20 and ga<=100
def sets(dc=0,dr=0):
    p={q:patch(q,dc,dr) for q in G}
    return [(x,a,b) for x in G if p[x] is not None for a in G if a!=x and p[a]==p[x] for b in G if p[b] is not None and p[b]!=p[x] and all(alike(c,x,a,b) for c in('fez','marrakesh'))]
def two_sources(S,dc=0,dr=0):
    I,O={},{}
    for c,l,lit,T in base:
        for x,a,b in S:
            if x in lit or x not in T: continue
            r=(bool(loud(*T[x])),int((DD[x,lit]<=4.3).sum()))
            if a in lit and b not in lit: I[nm(c),l,x]=r
            if b in lit and not any(patch(k,dc,dr)==patch(x,dc,dr) for k in lit): O[nm(c),l,x]=r
    return I,O
def two_neighbors(S,dc=0,dr=0):
    P=[]
    for c,l,lit,T in base:
        for x,a,b in S:
            if x in lit and a not in lit and b not in lit and a in T and b in T and not any(patch(k,dc,dr)==patch(b,dc,dr) for k in lit):
                n=lambda q:int((DD[q,lit]<=4.3).sum())-1; P.append((nm(c),l,x,a,b,*[round(float(v),1) for v in T[a]],bool(loud(*T[a])),n(a),*[round(float(v),1) for v in T[b]],bool(loud(*T[b])),n(b)))
    return P
of=lambda V:'%d of %d'%(sum(v[0] for v in V),len(V)); on=lambda P:'%d of %d pairs, only the outside one in %d'%(sum(p[7] and not p[11] for p in P),len(P),sum(p[11] and not p[7] for p in P))
if __name__=='__main__':
    print(__doc__); S=sets(); I,O=two_sources(S); print('\nmatched sets',len(S)); print('\n1. ONE NEIGHBOR, TWO PULSED QUBITS')
    for c in CH: print('   %-9s inside turned %s | outside turned %s'%(c,of([v for k,v in I.items() if k[0]==c]),of([v for k,v in O.items() if k[0]==c])))
    w=lambda D:[v for k,v in D.items() if k[0]!='kingston']; print('   fez and marrakesh: inside turned',of(w(I)),'| outside turned',of(w(O))); print('   all three: inside turned',of(list(I.values())),'| outside turned',of(list(O.values())))
    print('   only one pulsed qubit within 4.3 sites: inside turned',of([v for v in I.values() if v[1]==1]),'| outside turned',of([v for v in O.values() if v[1]==1])); print('   neighbors, by qubit number: inside',len({k[2] for k in I}),'| outside',len({k[2] for k in O}))
    print('   by neighbor, fez and marrakesh: every reading, inside | outside. A neighbor on each processor is its own row')
    N=sorted({(k[0],k[2]) for D in(I,O) for k in D if k[0]!='kingston'}); g=lambda D,n:[v for k,v in D.items() if (k[0],k[2])==n]
    for c in CH[:2]: print('     %-9s '%c+', '.join('q%d %s|%s'%(n[1],'%d/%d'%(sum(v[0] for v in g(I,n)),len(g(I,n))) if g(I,n) else '-','%d/%d'%(sum(v[0] for v in g(O,n)),len(g(O,n))) if g(O,n) else '-') for n in N if n[0]==c))
    i=[g(I,n) for n in N if g(I,n)]; o=[g(O,n) for n in N if g(O,n)]; print('   neighbors that turned at least once: inside %d of %d, outside %d of %d'%(sum(any(v[0] for v in x) for x in i),len(i),sum(any(v[0] for v in x) for x in o),len(o)))
    for s_ in(1,2): r=np.random.default_rng(s_); b=[]; [b.append(sum(v[0] for j in k for v in i[j])/sum(len(i[j]) for j in k)) for k in (r.integers(0,len(i),len(i)) for _ in range(1000))]; print('   inside share %.2f, 95%% range from redrawing neighbors, 1,000 draws, seed %d: %.2f to %.2f'%(sum(v[0] for x in i for v in x)/sum(map(len,i)),s_,*np.percentile(b,[2.5,97.5])))
    P=two_neighbors(S); print('\n2. ONE PULSED QUBIT, ONE RUN, TWO NEIGHBORS. Only the inside one turned in:'); print('   all three:',on(P))
    for c in CH: print('   %-9s'%c,on([p for p in P if p[0]==c]))
    print('   fez and marrakesh:',on([p for p in P if p[0]!='kingston'])); print('   the outside one had as many other pulsed qubits within 4.3 sites, or more:',on([p for p in P if p[12]>=p[8]])); s={p[2] for p in P}; print('   pulsed places',len(s),'| the inside one turned more often at',sum(sum(p[7]-p[11] for p in P if p[2]==x)>0 for x in s))
    print('   by name: processor, run, pulsed qubit | inside: turn (error), other pulsed qubits close by | outside: the same. * turned')
    for p in sorted(P): print('     %-9s %-12s q%-3d | q%-3d %6.1f (%.1f)%s %2d | q%-3d %6.1f (%.1f)%s %2d'%(p[0],p[1],p[2],p[3],p[5],p[6],'*' if p[7] else ' ',p[8],p[4],p[9],p[10],'*' if p[11] else ' ',p[12]))
    print('\n3. THE BORDERS MOVED, sets made again each time, all three processors')
    for dc,dr in itertools.product(range(4),range(2)): S=sets(dc,dr); I,O=two_sources(S,dc,dr); print('   %d columns, %d rows%s: sets %d | inside turned %s | outside turned %s | one run, two neighbors: only the inside one in %s'%(dc,dr,' (as drawn)' if (dc,dr)==(0,0) else '',len(S),of(list(I.values())),of(list(O.values())),on(two_neighbors(S,dc,dr))))
