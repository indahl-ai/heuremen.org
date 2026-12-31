# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Does the patch still count when the light close by is equal? Defined after the data, 30 December 2026. Every qubit in.
Turns come from patch_own.py, read from the raw shots. The 12 qubits between patches have no patch, so they are not here.
A cell = one processor, one number of links to the nearest pulsed qubit, one number of pulsed qubits within 4.3 sites on the plan. Only cells that hold both lit and dark readings are counted."""
import os,math,collections,numpy as np
src=open(os.path.expanduser('~/work/second check/left_out_s1/patch_all/patch_own.py')).read(); g={}; exec(src[:src.index("print('RUNS')")],g)
runs,links,edges,patch,loud=(g[k] for k in('runs','links','edges','patch','loud'))
def xy(q): r,k=divmod(q,20); return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
DD=np.array([[math.dist(xy(a),xy(b)) for b in range(156)] for a in range(156)])
base=[x for x in runs if not x[1].startswith('10-22')]
def rows(RR):
    out=[]
    for c,l,lit,T in RR:
        d,_=links(edges,lit); LP={patch(q) for q in lit}-{None}
        for q,(t,e) in T.items():
            if patch(q) is None or q in lit: continue
            out.append(dict(chip=c.replace('ibm_',''),links=d[q],near=int((DD[q,lit]<=4.3).sum()),lit=patch(q) in LP,loud=bool(loud(t,e))))
    return out
if __name__=='__main__':
    print(__doc__); R=rows(base); C=collections.defaultdict(list); [C[r['chip'],r['links'],r['near']].append(r) for r in R]; K=[v for v in C.values() if len({r['lit'] for r in v})==2]
    f=lambda V,s:'%d of %d'%(sum(r['loud'] for r in V if r['lit']==s),sum(r['lit']==s for r in V)); M=[r for v in K for r in v]
    print('\nall readings: own patch lit, turned',f(R,True),'| dark',f(R,False)); print('light close by made equal: own patch lit, turned',f(M,True),'| dark',f(M,False),'| cells',len(K))
    for c in('fez','kingston','marrakesh'): V=[r for r in M if r['chip']==c]; print('  ',c,'lit',f(V,True),'| dark',f(V,False))
