"""LL87 from raw, own sums (second check, 26 Dec 2026). Turn = phase(pulses) less phase(equal wait) after 8, divided by 8. Loud = 3 degrees a pulse or more AND over 3 of its own errors.
Places from the plan: qubit n: n%20<16 is column n%20 of row n//20; the four others are bridges between rows. Wires from IBM's own list, checked against the plan. Patch = 4 columns by 2 rows, bridges in the patch only if both ends agree.
Held neighbors out (HELD=1) or in (0). No row dropped for being faint: faint ones can't be called loud, and are counted."""
import sys,json,os,glob,collections,math,numpy as np
import hs
A=os.environ.get('EXP','../../experiments')+'/'; W=lambda x:(x+np.pi)%(2*np.pi)-np.pi; bits=lambda a,n:np.unpackbits(a,axis=1)[:,::-1][:,:n]
def xy(q): r,k=divmod(q,20); return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
D=np.array([[math.dist(xy(a),xy(b)) for b in range(156)] for a in range(156)])
def cut(dx=0,dy=0,w=4,h=2,nb=None):
    B={q:((xy(q)[0]+dx)//w,(q//20+dy)//h) for q in range(156) if q%20<16}
    for q in range(156):
        if q%20>=16: s={B[m] for m in nb[q]}; B[q]=s.pop() if len(s)==1 else None
    return B
def turn(z,meta,nS,sel):
    ph,r,n={},{},0
    for m in 'MD':
        v=[]
        for st in ('XX','YY'):
            a=np.concatenate([bits(z['fin_%d'%i],nS) for i,e in enumerate(meta) if e['mode']==m and e['setting']==st and all(e.get(k)==x for k,x in sel.items())]); v.append(1-2*a.mean(0)); n=len(a)
        ph[m]=np.arctan2(v[1],v[0]); r[m]=np.maximum(np.hypot(*v),1e-3)
    return np.degrees(W(ph['M']-ph['D']))/8, np.degrees(np.sqrt((1/r['M']**2+1/r['D']**2)/n))/8, r['D']
def rows():
    R=[]; nb=collections.defaultdict(set)
    for c in ('fez','kingston','marrakesh'):
        J=json.load(open(A+'2026-10-22-reach-run/job_reach_ibm_%s.json'%c)); _rp=A+'2026-10-22-reach-run/raw_reach_ibm_%s.npz'%c; z=np.load(_rp) if os.path.exists(_rp) else None
        if z is None:
            if os.environ.get('NO_REACH')!='1': sys.exit('own87.py stopped: %s is missing. It is in https://heuremen.org/runs/raw/reach_run.zip. To count without the reach run, set NO_REACH=1.'%_rp)
            print('reach run left out on %s, NO_REACH=1: no raw file at %s'%(c,_rp))
        for a,b in J['info']['coupling_edges']: nb[a].add(b); nb[b].add(a)
        for i,l in enumerate(J['info']['layouts'] if z is not None else []): t,e,r=turn(z,J['meta'],len(l['S']),dict(layout=i,N=8)); R+=[(c,'reach%d'%l['centre'],q,t[k],e[k],r[k],frozenset(l['E'])) for k,q in enumerate(l['S'])]
        J=json.load(open(A+'2026-10-21-control-run/job_ibm_%s.json'%c)); z=np.load(A+'2026-10-21-control-run/raw_ibm_%s.npz'%c)
        for nm,K,E in (('39',39,J['E']),('ten',10,J['K10']),('q0',1,J['K1'])):
            arm='S' if K==39 else sorted({m['arm'] for m in J['meta'] if m.get('K')==K and m['mode']=='M'})[0]
            sel=dict(arm=arm,N=8,K=K); 
            # the wait belongs to the same arm if it has one
            ms=[m for m in J['meta'] if m['arm']==arm and m['N']==8]; 
            M2=[dict(m,K=K) if m['mode']=='D' and m['arm'] in (arm,'S') and not any(x['mode']=='D' and x.get('K')==K and x['arm']==arm for x in J['meta']) else m for m in J['meta']]
            M2=[dict(m,arm=arm) if m['mode']=='D' and m.get('K')==K and m['arm']=='S' else m for m in M2]
            t,e,r=turn(z,M2,len(J['S']),sel); R+=[(c,nm,q,t[k],e[k],r[k],frozenset(E)) for k,q in enumerate(J['S'])]
    for q in range(156): assert all(D[q,m]<=1.01 for m in nb[q]),(q,nb[q])
    return [x for x in R if x[2] not in hs.held(x[0])],nb
loud=lambda x:abs(x[3])>=3 and abs(x[3])>3*x[4]
if __name__=='__main__':
    R,nb=rows(); B=cut(nb=nb); print('HELD OUT' if hs.ON else 'EVERYBODY','rows',len(R),'seats',len({(x[0],x[2]) for x in R}),'| each arm, chip:',collections.Counter((x[0][0],x[1]) for x in R))
    U=[x for x in R if B[x[2]] is not None]; br=[x for x in R if B[x[2]] is None]
    I=lambda x,B=B:any(B[m]==B[x[2]] for m in x[6]); near=lambda x:min(D[x[2],m] for m in x[6])
    def say(t,X,B=B):
        i=[x for x in X if I(x,B)]; o=[x for x in X if not I(x,B)]; f=lambda y:'%d of %d loud (%.1f in 100), middle %.2f'%(sum(map(loud,y)),len(y),100*np.mean([loud(x) for x in y]) if y else 0,np.median([abs(x[3]) for x in y]) if y else 0); print('  %-22s lit: %s | dark: %s'%(t,f(i),f(o)))
    say('all',U); [say(c,[x for x in U if x[0]==c]) for c in ('fez','kingston','marrakesh')]; [say(a,[x for x in U if x[1]==a]) for a in ('39','ten','q0','reach69','reach71','reach90')]
    print('  dark and loud, by name:',[(x[0],x[1],x[2],round(x[3],1),round(x[4],1)) for x in U if not I(x) and loud(x)])
    print('  dark, 3 degrees or more, inside the error:',[(x[0],x[1],x[2],round(x[3],1),round(x[4],1)) for x in U if not I(x) and abs(x[3])>=3 and not loud(x)])
    print('  too faint to call loud at 3 (error over 1): lit %d, dark %d'%tuple(sum(x[4]>1 and I(x)==b for x in U) for b in (True,False)))
    X=[x for x in U if nb[x[2]]&x[6] and not I(x)]; print('  wired across the line, own patch dark: %d rows, %d loud, seats %s, middle %.2f'%(len(X),sum(map(loud,X)),sorted({x[2] for x in X}),np.median([abs(x[3]) for x in X])))
    print('  SAME NEAREST DISTANCE, lit against dark'); 
    for a,b in ((0,1.1),(1.1,2.1),(2.1,3.1),(3.1,4.3)): say('nearest %.1f to %.1f'%(a,b),[x for x in U if a<near(x)<=b])
    print('  bridges between patches: %d rows, %d loud'%(len(br),sum(map(loud,br))))
    print('  SAME SEAT, SAME CHIP, patch lit in one layout and dark in another'); G=collections.defaultdict(lambda:([],[]))
    for x in U: G[x[0],x[2]][not I(x)].append(loud(x))
    G={k:v for k,v in G.items() if v[0] and v[1]}; print('   %d seats: loud when lit %.3f, when dark %.3f'%(len(G),np.mean([np.mean(v[0]) for v in G.values()]),np.mean([np.mean(v[1]) for v in G.values()])))
    print('  OTHER CUTS OF THE SAME SIZE'); [say('cols+%d rows+%d'%(dx,dy),[x for x in R if cut(dx,dy,nb=nb)[x[2]] is not None],cut(dx,dy,nb=nb)) for dy in (0,1) for dx in range(4) if dx or dy]
