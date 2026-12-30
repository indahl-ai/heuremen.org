# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys,os,json,numpy as np,multiprocessing as mp
sys.path.insert(0,os.path.expanduser('~/work/seat/late_turn')); import split as S
L=S.L; CH=('fez','kingston','pittsburgh','boston','aachen','marrakesh','phoenix')
def world(o,l,shape,cut,g):
    H=[{k:v[h] for k,v in o.items()} for h in(0,1)]; full={k:(v[0]+v[1])/2 for k,v in o.items()}; kt=np.radians(S.turns(H,l,'curve' if shape=='curve' else 'line')[0][0]); T0=full[('T',0)]
    u={0:0*kt}; rate=None; ks=sorted(n for t,n in o if t=='K'); a0=np.angle(T0)

    s=np.angle(full[('K',ks[0])]*np.conj(T0))/ks[0]
    for n in ks[1:]:
        if n<=6: p=np.angle(full[('K',n)]*np.conj(T0)); s=(s*n+S.wr(p-s*n))/n
    rate=s/l
    for t in(10,20,30): p=np.angle(full[('T',t)]*np.conj(T0)); u[t]=rate*t+S.wr(p-rate*t); rate=u[t]/t
    M=np.array([[t,t*t] for t in(10,20,30)],float); co=np.linalg.lstsq(M,np.array([u[t] for t in(10,20,30)]),rcond=None)[0]
    def w(x):
        if shape=='curve': return co[0]*x+co[1]*x*x
        a=min(int(x//10)*10,20); return u[a]+(u[a+10]-u[a])*(x-a)/10
    Tr={k:abs(full[k])*np.exp(1j*(a0+(w(k[1]) if k[0]=='T' else w(k[1]*l)+kt*k[1]*(1-(cut if k[1]==9 else 0))))) for k in o}
    return [{k:Tr[k]+o[k][2]*(g.normal(size=len(kt))+1j*g.normal(size=len(kt))) for k in o} for _ in(0,1)],{k:o[k][2] for k in o}
def page(rows):
    a=[(np.median(p[abs(p)<120]),np.median(y[abs(p)<120])) for p,y in rows]; a=np.array(a); return a
def job(a):
    c,Rc,fill,shape,cut,sd=a; g=np.random.default_rng(1000+sd); Rn=[]; pg=[]
    for ch,run,o in Rc:
        H,sg=world(o,L[ch],shape,cut,g); Rn.append((ch,run,{k:[H[0][k],H[1][k],sg[k]] for k in o})); k,y=S.turns(H,L[ch],fill)[0]; pg.append((9*k,y))
    v=S.pieces(Rn,fill); v5=S.pieces(Rn,fill,None,0,5); m=np.median(page(pg),0)
    return (c,fill,shape,cut),(100*(1-sum(r[2] for r in v)/sum(r[3] for r in v)),100*(1-sum(r[2] for r in v5)/sum(r[3] for r in v5)),100*(1-m[1]/m[0]))
if __name__=='__main__':
    os.chdir(S.D); todo=[(r['chip'],r['run'],[w for w in r['turn']['W'] if w not in (84,86,144) and not (r['chip']=='marrakesh' and w in (13,15,111,113,115,119))]) for r in json.load(open('turn_equation_rows.json')) if r['turn'] and '9' in r['turn']['seen'] and not(r['run'] in('901','902','903') and r['chip'] in('fez','pittsburgh'))]
    with mp.Pool(8) as p:
        R=p.map(S.load,todo,chunksize=2); R=[r for r in R if ('K',9) in r[2] and 9*L[r[0]]<=30.5]; B={c:[r for r in R if r[0]==c] for c in CH}
        jobs=[(c,B[c],f,s,w,i) for c in CH for f in('curve','line') for s in('curve','line') for w in(0.,.15) for i in range(24)]; res={}
        for k,v in p.imap_unordered(job,jobs,chunksize=6): res.setdefault(k,[]).append(v)
    f='%5.1f [%5.1f,%5.1f]'
    for j,nm in((0,'SPLIT SHOTS, every seat'),(1,'SPLIT SHOTS, signal 5 errors or more')):
        print('\n##',nm,'| fake: every pulse equal, then 9th-pulse turn cut 15% (mean, sd) in worlds shaped like the fill, then in the other shape | DATA')
        for fi in('curve','line'):
            ot='line' if fi=='curve' else 'curve'
            for c in CH:
                q=lambda s,w:np.array(res[(c,fi,s,w)])[:,j]; v=S.pieces(B[c],fi,None,0,5*j)
                print(' %-5s %-10s'%(fi,c),' '.join('%5.1f(%3.1f)'%(q(s,w).mean(),q(s,w).std()) for s in(fi,ot) for w in(0.,.15)),'|',f%S.low(v,2,3),'| runs low %d of %d'%(sum(r[2]<r[3] for r in v),len(v)))
    print("\n## THE PAGE'S OWN METHOD, signed medians | data predicted, seen, % low | % low in worlds where every pulse is equal: middle [2.5, 97.5] of 24, same shape, other shape")
    for fi in('curve','line'):
        for c in CH:
            pg=[]
            for ch,run,o in B[c]: k,y=S.turns([{k:v[h] for k,v in o.items()} for h in(0,1)],L[ch],fi)[0]; pg.append((9*k,y))
            a=page(pg); m=np.median(a,0); g=np.random.default_rng(1); bs=[]
            for _ in range(2000): x=np.median(a[g.integers(0,len(a),len(a))],0); bs.append(100*(1-x[1]/x[0]))
            print(' %-5s %-10s %+6.1f %+6.1f'%(fi,c,*m),f%(100*(1-m[1]/m[0]),*np.percentile(bs,[2.5,97.5])),'|',' '.join(f%tuple(np.percentile(np.array(res[(c,fi,s,0.)])[:,2],[50,2.5,97.5])) for s in(fi,'line' if fi=='curve' else 'curve')))
