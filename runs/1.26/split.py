# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys,os,json,numpy as np,multiprocessing as mp,collections,re
D=os.path.expanduser('~/work/check_m/catA/repo/checks/reads_seat/look_up_jumps'); os.chdir(D); sys.path.insert(0,D); sys.dont_write_bytecode=True
import equation as E; tl=E.true_looks; L=E.L; P=E.P
wr=lambda x:(x+np.pi)%(2*np.pi)-np.pi
def load(a):
    chip,run,W=a; W=np.array(W); o=tl.ours(chip,run); cp=set(tl.copies(chip,run)); z=np.load(f'{P}ibm_{chip}/run{run}_results.npz'); A={}
    for k in z.files:
        b,reg=k.split('__'); i=int(reg[1:])
        if b[0] in 'FTK' and (b not in A or i>A[b][0]): A[b]=(i,k)
    F0,F1=z[A['F0'][1]][:,W],z[A['F1'][1]][:,W]; c0=F0.mean(0); d=F1.mean(0)-c0
    N={n:f'K{k}' for k,n in o.items() if k not in cp and f'K{k}|X' in A}; arms={('T',t):f'T{t}' for t in (0,10,20,30)}; arms.update({('K',n):b for n,b in N.items() if n<=9})
    out={}
    for key,b in arms.items():
        v=[2*np.real((z[A[b+s][1]][:,W]-c0)*np.conj(d))/abs(d)**2-1 for s in('|X','|Y')]
        out[key]=[v[0][h::2].mean(0)-1j*v[1][h::2].mean(0) for h in (0,1)]+[np.sqrt((v[0].var(0)+v[1].var(0))/2/(len(v[0])/2))]
    return chip,run,out
def turns(H,l,fill):
    full={k:(H[0][k]+H[1][k])/2 for k in H[0]}; T0=full[('T',0)]; ph=lambda k:np.angle(full[k]*np.conj(T0)); ns=sorted(n for t,n in full if t=='K'); early=[n for n in ns if n<=6]; ea=np.array(early,float)
    U={}; s=ph(('K',early[0]))/early[0]; U[('K',early[0])]=s*early[0]
    for n in early[1:]: p=ph(('K',n)); U[('K',n)]=s*n+wr(p-s*n); s=U[('K',n)]/n
    rate=s/l
    for t in(10,20,30): p=ph(('T',t)); U[('T',t)]=rate*t+wr(p-rate*t); rate=U[('T',t)]/t
    def tn(u):
        if fill=='curve':
            M=np.array([[t,t*t] for t in(10,20,30)],float); co=np.linalg.lstsq(M,np.array([u[('T',t)] for t in(10,20,30)]),rcond=None)[0]; idle=lambda x:co[0]*x+co[1]*x*x
        else:
            def idle(x):
                a=min(int(x//10)*10,20); lo=u[('T',a)] if a else 0; return lo+(u[('T',a+10)]-lo)*(x-a)/10
        k=np.sum([n*(u[('K',n)]-idle(n*l)) for n in early],0)/np.sum(ea**2); return k,(u[('K',9)]-idle(9*l) if ('K',9) in u else None),idle
    k,_,idle=tn(U); p=ph(('K',9)); base=9*k+idle(9*l); U[('K',9)]=base+wr(p-base)
    res=[tn(U)[:2]]
    for h in H:
        q0=np.angle(h[('T',0)]*np.conj(T0)); u={k:U[k]+wr(np.angle(h[k]*np.conj(full[k]))-q0) for k in U}; res.append(tn(u)[:2])
    return [(np.degrees(x),np.degrees(y)) for x,y in res]
def pieces(R,fill,world=None,seed=0,cut=0):
    rows=[]; g=np.random.default_rng(seed)
    for chip,run,o in R:
        if ('K',9) not in o or 9*L[chip]>30.5: continue
        l=L[chip]; H=[{k:v[h] for k,v in o.items()} for h in(0,1)]; good=np.minimum(abs(H[0][('K',9)]+H[1][('K',9)])/2/(o[('K',9)][2]/np.sqrt(2)),99)>=cut
        if world is not None:
            full={k:(v[0]+v[1])/2 for k,v in o.items()}; kt=np.radians(turns(H,l,fill)[0][0]); Tr={}
            for k,v in o.items():
                m=full[k]
                if k[0]=='K':
                    n=k[1]; t=n*l; a=min(int(t//10)*10,20); f=(t-a)/10; A0,A1=full[('T',a)],full[('T',a+10)]
                    m=abs(full[k])*np.exp(1j*(np.angle(A0)+f*np.angle(A1*np.conj(A0))))*np.exp(1j*kt*n*(1-(world if n==9 else 0)))
                Tr[k]=m
            H=[{k:Tr[k]+o[k][2]*(g.normal(size=len(o[k][2]))+1j*g.normal(size=len(o[k][2]))) for k in o} for _ in(0,1)]
        r=turns(H,l,fill); num=den=0; c=0
        for i,j in((1,2),(2,1)):
            w=r[i][0]; m=(abs(9*w)>=10)&good; s=np.sign(w[m]); num+=np.sum(s*r[j][1][m]); den+=np.sum(s*9*r[j][0][m]); c+=int(m.sum())
        k,y=r[0]; m=(abs(9*k)>=10)&good; s=np.sign(k[m]); rows.append((chip,run,num,den,c/2,np.sum(s*y[m]),np.sum(abs(9*k[m]))))
    return rows
def low(v,a,b,seed=1,B=2000):
    x=np.array([[r[a],r[b]] for r in v],float); g=np.random.default_rng(seed); i=g.integers(0,len(x),(B,len(x))); bs=1-x[i,0].sum(1)/x[i,1].sum(1); return 100*(1-x[:,0].sum()/x[:,1].sum()),*(100*np.percentile(bs,[2.5,97.5]))
if __name__=='__main__':
    todo=[(r['chip'],r['run'],r['turn']['W']) for r in json.load(open('turn_equation_rows.json')) if r['turn'] and '9' in r['turn']['seen'] and not(r['run'] in('901','902','903') and r['chip'] in('fez','pittsburgh'))]
    with mp.Pool(6) as p: R=p.map(load,todo,chunksize=2)
    f='%6.1f [%5.1f, %5.1f]'
    CH=('fez','kingston','pittsburgh','boston','aachen','marrakesh','phoenix')
    for cut in (0,5):
        print('\n#### '+('EVERY SEAT IN' if not cut else 'SEATS WITH SIGNAL 5 ERRORS OR MORE AT 9 PULSES'))
        for fill in('curve','line'):
            print(' fill:',fill,'| plants: mean of 40 fake worlds, equal then cut 15 | DATA split shots [95%] | seed 2 | old way, same shots')
            for c in CH:
                Rc=[x for x in R if x[0]==c]; pl=[]
                for w in(0.0,.15):
                    x=[]
                    for sd in range(40): v=pieces(Rc,fill,w,sd,cut); x.append(100*(1-sum(r[2] for r in v)/sum(r[3] for r in v)))
                    pl.append((np.mean(x),np.std(x)))
                v=pieces(Rc,fill,None,0,cut)
                print('  %-10s runs %2d big %4d | %5.1f (%4.1f) %5.1f (%4.1f) |'%(c,len(v),sum(r[4] for r in v),*pl[0],*pl[1]),f%low(v,2,3),'|',f%low(v,2,3,2),'|',f%low(v,5,6),flush=True)
