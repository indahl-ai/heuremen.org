"""Same qubit, same chip, same number of couplings to the nearest pulsed qubit: patch lit in one layout, dark in another.
Layouts: 39, ten and q0 (21 October control run) and the three reach layouts (22 October). Printed twice: the qubits listed in hs.py left out, then every qubit in.
A comparison is one qubit at one coupling distance with at least one lit and one dark layout. It counts as turned when any layout on that
side turned 3 degrees or more a pulse and by more than three errors (the rule in own87.py). Run: EXP=../../experiments python3 same_qubit.py
Raw reach files: Zenodo record 25304674, or runs/raw/reach_run.zip on this site, placed in EXP/2026-10-22-reach-run/."""
import collections
import own87 as o
for left_out in (1,0):
    o.hs.ON=left_out; print('LISTED QUBITS LEFT OUT' if left_out else 'EVERY QUBIT IN')
    R,nb=o.rows(); B=o.cut(nb=nb)
    def links(E):
        d={q:0 for q in E}; f=list(E)
        while f:
            g=[]
            for a in f:
                for b in nb[a]:
                    if b not in d: d[b]=d[a]+1; g.append(b)
            f=g
        return d
    L={E:links(E) for E in {x[6] for x in R}}
    close=lambda x:sum(o.D[x[2],m]<=4.3 for m in x[6])
    G=collections.defaultdict(lambda:([],[]))
    for x in R:
        if B[x[2]] is not None: G[x[0],x[2],L[x[6]][x[2]]][not any(B[m]==B[x[2]] for m in x[6])].append(x)
    G={k:v for k,v in sorted(G.items()) if v[0] and v[1]}
    for k,(l,d) in G.items(): print(k,'LIT',[(x[1],round(float(x[3]),1),'turned' if o.loud(x) else '','pulsed close by %d'%close(x)) for x in l],'DARK',[(x[1],round(float(x[3]),1),'turned' if o.loud(x) else '','pulsed close by %d'%close(x)) for x in d])
    assert all(len({x[2] for x in l+d})==1 for l,d in G.values())
    print('comparisons',len(G),'| turned with the patch lit',sum(any(map(o.loud,l)) for l,d in G.values()),'| turned with it dark',sum(any(map(o.loud,d)) for l,d in G.values()))
    p=[(close(a),close(b)) for l,d in G.values() for a in l for b in d]
    print('pairings of one lit layout with one dark layout:',len(p),'(a different unit from comparisons, never set over the same total)'); print('  pulsed qubits within 4.3 sites: more on the lit side %d, equal %d, fewer %d'%(sum(a>b for a,b in p),sum(a==b for a,b in p),sum(a<b for a,b in p)))
