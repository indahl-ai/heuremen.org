# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,json,re,importlib,numpy as np
sys.dont_write_bytecode=True; D=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,D)
from multiprocessing import Pool
CH={'fez':('updown',[901,902,903],1.664),'kingston':('updown_kingston',None,2.179),'pittsburgh':('updown_pittsburgh',[901,902,903],2.179),'marrakesh':('updown_marrakesh',None,2.684)}
Kg=np.radians(np.arange(-180,180,.1))
def T_of(c,r,L):
    from fall import R
    b=f'{R}/data/fire/ibm_{c}/run{r}'; m=json.load(open(b+'_meta.json')); z=np.load(b+'_results.npz'); q=np.array(m['all_q']); w={x['key']:x['pre_waits_realized_us'][0] for x in m['circuits']}
    c0=z['F0__L1'].mean(0); d=z['F1__L1'].mean(0)-c0; u=lambda a:((a-c0)*np.conj(d)).real/abs(d)**2; pre='S1' if c=='kingston' else 'K'
    E=lambda k,l:(lambda v:v[0]+1j*v[1])([(2*u(z[f'{k}|{x}__L{l}'])-1).mean(0) for x in 'XY'])
    ks=[k for k in range(1,10) if f'{pre}{k}|X__L{k+1}' in z.files and (c!='kingston' or k in(1,2,3,4,6,8))]; ka=np.array(ks,float); t0=E('T0',1); ts=[0,10,20,30]; wt=np.array([w[f'T{t}|X'] for t in ts]); pt=np.unwrap(np.array([np.angle(E(f'T{t}',1)/t0) for t in ts]),axis=0); pk=np.array([E(f'{pre}{k}',k+1)/t0 for k in ks]); o={}
    for nm,deg in(('line',1),('bend',2)):
        cf=np.polyfit(wt,pt,deg); cf=np.vstack([cf[:-1],0*cf[:1]]); wait=np.array([np.polyval(cf[:,i],ka*L) for i in range(len(q))]).T; ph=np.angle(pk*np.exp(-1j*wait)); best=np.array([Kg[np.argmax(1+np.cos(ph[:,i][:,None]-np.outer(ka,Kg)).sum(0))] for i in range(len(q))]); res=np.angle(np.exp(1j*(ph-np.outer(ka,best)))); o[nm]=np.degrees(best+(ka[:,None]*res).sum(0)/(ka**2).sum()); o[nm+'_left']=np.degrees(np.sqrt((res**2).mean(0)))
    o['rate']=np.degrees(np.polyfit(wt,pt,1)[0]); o['raw']=np.degrees(np.angle(pk)); return {int(q[i]):{k:(v[:,i].round(0).tolist() if v.ndim>1 else float(v[i])) for k,v in o.items()} for i in range(len(q))}
def job(a):
    c,r=a; M=importlib.import_module(CH[c][0]); x=M.run(r); x['chip']=c; x['new']=T_of(c,r,CH[c][2]); return x
def share(X,key,cut,nm):
    N={}
    for x in X:
        for j,n in enumerate(x['un']):
            i=np.where(x['dd'][:,j]<=2)[0]; T=x['T'][j] if key=='T' else x['new'][n][key]
            if not len(i) or (x['dd'][i,j]==1).any() or abs(T)>=cut or not np.isfinite(T): continue
            w=1/(x['e'][i,j]**2).sum(); g=x['g'][i,j].sum(); v=N.setdefault(n,[0,0,[],[]]); v[0]+=w*g*T; v[1]+=w*T*T; v[2].append(round(float(T),1)); v[3].append(round(float(g),1))
    Q=sorted(N,key=lambda n:-N[n][1]); a=np.array([N[n][0] for n in Q]); c=np.array([N[n][1] for n in Q]); f=lambda I:a[I].sum(-1)/c[I].sum(-1); r=np.percentile(f(np.random.default_rng(1).integers(0,len(Q),(4000,len(Q)))),[2.5,97.5]).round(2).tolist()
    print('>>  ',nm,'%d names, share %+.3f, 95%% %s, without the ten heaviest %+.2f (%.2f) | heaviest: %s'%(len(Q),a.sum()/c.sum(),r,a[10:].sum()/c[10:].sum(),1/np.sqrt(c[10:].sum()),'; '.join('q%d %.0f%% own %+.2f turn %s'%(n,100*N[n][1]/c.sum(),N[n][0]/N[n][1],N[n][2][:4]) for n in Q[:5])))
if __name__=='__main__':
    todo=[(c,r) for c,(m,R,_) in CH.items() for r in (R or importlib.import_module(m).RUNS)]
    with Pool(9) as p: Y=p.map(job,todo,chunksize=1)
    o=[]
    for x in Y:
        for j,n in enumerate(x['un']):
            i=np.where(x['dd'][:,j]<=2)[0]
            if not len(i): continue
            N=x['new'][n]; g=float(x['g'][i,j].sum()); v=float((x['e'][i,j]**2).sum())
            o.append([x['chip'],int(x['run']),int(n),int((x['dd'][i,j]==1).any()),round(float(x['T'][j]),3),round(N['line'],3),round(N['bend'],3),round(g,4),float('%.6g'%v),N['raw']])
    json.dump(dict(columns=['processor','run','qubit','wired to a pulsed qubit (1 yes)','turn a pulse as first counted, step by step','turn a pulse, all pulse rows fitted at once, straight wait','the same, curved wait','turn added per extra pulse that found the pulsed qubit in 1, degrees','its error squared','angle after each pulse count, degrees, against no wait and no pulse'],rows=o),open(os.path.join(D,'shares_rows.json'),'w')); print(len(o))
