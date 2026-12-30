# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""CURVED WAIT. 1.26, second count: which runs stand alone, and the same count when repeats are matched by which qubits were pulsed, on the neighbors both runs could read. Defined after the data."""
import sys,os,json,collections,multiprocessing as mp,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import repeats_all_runs as RA; S=RA.S; L=S.L
CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
def lay(c,r): e=[x for x in CAT if 'ibm_'+c in x['chips'] and int(r) in x['runs']]; return tuple(sorted(map(int,e[0]['looked_at']))) if e else None
if __name__=='__main__':
    print(__doc__); os.chdir(S.D); J=[r for r in json.load(open('turn_equation_rows.json')) if r['turn'] and '9' in r['turn']['seen']]; todo=[(r['chip'],r['run'],r['turn']['W']) for r in J]
    with mp.Pool(8) as p: R0=p.map(S.load,todo,chunksize=2)
    print('901 to 903:',[(c,r,len(W),'9 pulses fit in 30 us' if 9*L[c]<=30.5 else '9 pulses last %.1f us, past the waits'%(9*L[c]),('K',9) in x[2]) for (c,r,W),x in zip(todo,R0) if r[:2]=='90' and c in('fez','pittsburgh')]); R=[]; prev=None; gid=0; G=collections.defaultdict(list)
    for (c,r,W),x in sorted(zip(todo,R0),key=lambda t:(t[0][0],int(t[0][1]))):
        if ('K',9) not in x[2] or 9*L[c]>30.5: continue
        if prev is None or prev[0]!=c or prev[2]!=W or int(r)!=int(prev[1])+1: gid+=1
        R.append((c,r,x[2],W,gid)); prev=(c,r,W); G[c,lay(c,r)].append((r,W,gid))
    n=collections.Counter(x[4] for x in R); print('used by the page count: %d runs of %d'%(sum(v for v in n.values() if v>1),len(R))); print('alone:',', '.join('%s %s'%(x[0],x[1]) for x in R if n[x[4]]==1))
    m={k:v for k,v in G.items() if len(v)>1 and k[1]}; print('layouts by pulsed qubits: %d, with a repeat %d, runs in those %d; no layout on file %s; still alone %s'%(len(G),len(m),sum(map(len,m.values())),[(k[0],[a[0] for a in v]) for k,v in G.items() if not k[1]],[(k[0],v[0][0]) for k,v in G.items() if len(v)==1]))
    T=RA.one(R,'curve'); K={(t[0],t[1]):t for t in T}
    for lab,skip in (('901 to 903 out',True),('every run in',False)):
        for cut in(5,0):
            X=[]
            for (c,l),v in G.items():
                v=[a for a in v if not(skip and a[0] in('901','902','903') and c in('fez','pittsburgh'))]; ts=[K[c,a[0]] for a in v]
                if len(ts)<2 or l is None: continue
                ix=[{w:j for j,w in enumerate(t[3])} for t in ts]
                for i,t in enumerate(ts):
                    for w,j in ix[i].items():
                        q=[u[4][ix[k][w]] for k,u in enumerate(ts) if k!=i and w in ix[k] and u[6][ix[k][w]]>=cut]
                        if q and t[6][j]>=cut: X.append((c,(c,l),w,np.mean(q),t[4][j],t[5][j]))
            print('\n%s, signal cut %d | low at nine: 3 to 20 | 3 and up'%(lab,cut))
            for c in RA.CH+(None,): print('  %-10s'%(c or 'ALL SEVEN'),' | '.join('%5.1f [%5.1f,%5.1f] n%4d q%3d'%RA.low([x for x in X if c is None or x[0]==c],a,b,3000) for a,b in((3,20),(3,999))))
