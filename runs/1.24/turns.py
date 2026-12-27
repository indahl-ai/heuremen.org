"""H-3. THE TURN ADDS UP. Each neighbor's turn a pulse is frozen from the 21 Oct 2026 control run (2, 4 and 8 pulses). It then calls the turn after 8 pulses on 22 Oct, and undoes 8 pulses back to 4.
Nothing is refit. A neighbor lands if it's inside 2 errors.   python3 turns.py held   our first count (13 seats left out)      python3 turns.py all   every neighbor"""
import os,sys,json
import numpy as np
LEFT={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{13,15,84,86,113,115,144}}   # seats our first count left out: they were on hold for other tests
B=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data',''); wr=lambda x:(x+180)%360-180; mode=sys.argv[1]; assert mode in ('held','all'); tot={}
for c in ('fez','kingston','marrakesh'):
    bits=lambda a,k:((a[:,a.shape[1]-1-k//8]>>(k%8))&1).astype(int)
    def load(job,raw,Ns):
        J=json.load(open(B+job%c)); z=np.load(B+raw%c); S=J['S']; M=J['meta']; Z={}; V={}; iq=J.get('meas_type')=='kerneled' or 'iq' in job or 'flip' in job
        if iq:
            C=[np.concatenate([z['c_%d'%i] for i,m in enumerate(M) if m['arm']=='CAL' and m['state']==s])[:,S] for s in '01']; m0,m1=C[0].mean(0),C[1].mean(0); u=m1-m0; one=lambda x:np.real((x-m0)*np.conj(u))/abs(u)**2>.5
            p0,p1=one(C[0]).mean(0),one(C[1]).mean(0)
        for N in Ns:
            for md in 'MD':
                v=[];n=0
                for st in ('XX','YY'):
                    a=np.concatenate([z['fin_%d'%i] for i,m in enumerate(M) if (m['arm'],m.get('mode'),m.get('N'),m.get('setting'))==('S',md,N,st)]); n=len(a)
                    v.append((1-2*one(a if a.shape[1]==len(S) else a[:,S])).mean(0) if iq else np.array([(1-2*bits(a,k)).mean() for k in range(len(S))]))
                # raw runs: take out the reader's own lean, from the 0 and 1 spots of the same job
                if iq: v=[(x-(1-p0-p1))/(p1-p0) for x in v]
                Z[md,N]=v[0]+1j*v[1]; V[md,N]=1/np.sqrt(n)/((p1-p0) if iq else 1)
        return S,Z,V,J['job_id']
    S,Z,V,j0=load('control_run/job_ibm_%s.json','control_run/raw_ibm_%s.npz',(2,4,8)); r={N:Z['M',N]/Z['D',N] for N in (2,4,8)}; K=np.arange(-90,90,.02)
    er=lambda Z,V,N:np.degrees(np.sqrt((V['M',N]/abs(Z['M',N]))**2+(V['D',N]/abs(Z['D',N]))**2))
    W={N:1/(er(Z,V,N)**2+4) for N in r}; cost=sum(wr(np.degrees(np.angle(r[N]))[:,None]-N*K)**2*W[N][:,None] for N in r); k=K[cost.argmin(1)]; ek=1/np.sqrt(sum(N*N*W[N] for N in r))
    l=(2*np.log(abs(r[2]))+4*np.log(abs(r[4]))+8*np.log(abs(r[8])))/84; ok=np.array([mode=='all' or q not in LEFT[c] for q in S]); out=[int(q) for q,x in zip(S,ok) if not x]
    print('%s | turns frozen from job %s | neighbors on file %d, used %d, left out %s%s'%(c,j0,len(S),ok.sum(),out or 'nobody',' (on hold for other tests)' if out else ''))
    S2,Y,U,j=load('flipcheck_run2/flipjob_ibm_%s.json','flipcheck_run2/flipraw_ibm_%s.npz',(4,8)); assert list(S2)==list(S); p=np.flatnonzero(ok)
    rng=np.random.default_rng(3); R=Y['M',8]/Y['D',8]; t=np.degrees(np.angle(R)); d=wr(t-8*k); e=np.sqrt(er(Y,U,8)**2+(8*ek)**2); land=abs(d)<2*e; deal=np.median([np.sum(abs(wr(t[p]-8*rng.permutation(k[p])))<2*e[p]) for _ in range(500)])
    A=R; Bk=Y['M',4]/Y['D',4]; g=A*np.exp(-1j*np.radians(4*k)-4*l); db=np.degrees(np.angle(g/Bk)); eb=np.sqrt(er(Y,U,8)**2+er(Y,U,4)**2+(4*ek)**2); back=abs(db)<2*eb; raw=np.degrees(np.angle(A/Bk)); still=abs(raw)<2*eb
    x=dict(used=ok.sum(),land=(land&ok).sum(),nolight=((abs(wr(t))<2*e)&ok).sum(),shuffled=int(deal),back=(back&ok).sum(),not_undone=(still&ok).sum())
    print('   8 pulses the next day (job %s): land %d of %d | if light did nothing %d | names shuffled %d | middle miss %.1f deg, error %.1f || undo 8 back to 4: land %d, not undone %d'%(j,x['land'],x['used'],x['nolight'],x['shuffled'],np.median(abs(d[ok])),np.median(e[ok]),x['back'],x['not_undone']))
    for a,b_ in x.items(): tot[a]=tot.get(a,0)+int(b_)
    for i,q in enumerate(S):
        if q in LEFT[c]: print('   added, %s q%d: '%(c,q)+('left out' if mode=='held' else 'turn a pulse %+.1f, called %+.1f, read %+.1f, off %+.1f, error %.1f, arrow left while waiting %.2f: %s | undo to 4 off %+.1f, error %.1f: %s'%(k[i],wr(8*k[i]),t[i],d[i],e[i],abs(Y['D',8][i]),'LANDS' if land[i] else 'MISSES',db[i],eb[i],'LANDS' if back[i] else 'MISSES')))
    if mode=='all': print('   every miss: '+', '.join('q%d %+.0f (error %.1f)'%(S[i],d[i],e[i]) for i in np.flatnonzero(~land)))
print('ALL THREE CHIPS',tot)
