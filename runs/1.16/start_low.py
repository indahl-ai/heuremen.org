# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
g=np.random.default_rng(2); med=np.median
def ci(v): return tuple(np.percentile([med(g.choice(v,len(v))) for _ in range(4000)],[2.5,97.5]))
for d,c,nm in (('deciding_runs/','fez','fez'),('deciding_runs/','kingston','kingston'),('excitation_kingston/','kingston','kingston, repeat with more shots'),('deciding_runs/','marrakesh','marrakesh')):
    j=json.load(open(A+d+'job_excitation_ibm_%s.json'%c)); z=np.load(A+d+'raw_excitation_ibm_%s.npz'%c); E,S=j['info']['E'],j['info']['S']; M=j['meta']; r={}; print('\n'+nm)
    p=np.mean([np.stack([bits(z['m%d_%d'%(h,i)],len(E)).mean(0) for h in range(8)]) for i,m in enumerate(M) if m['mode']=='M0' and m['N']==8],0)*100
    f=lambda v:' '.join('%.2f'%x for x in v); print('  started low, reads excited at each of eight pulses, in 100'); print('    middle of the 39:   '+f(med(p,1))); print('    average of the 39:  '+f(p.mean(1)))
    bad=[i for i in np.argsort(-p.mean(0)) if p[:,i].mean()>5]; print('    over 5 in 100 on average, %d: '%len(bad)+', '.join('q%d %.0f'%(E[i],p[:,i].mean()) for i in bad)); print('    average of the other %d: '%(39-len(bad))+f(np.delete(p,bad,1).mean(1)))
    print('    first to eighth pulse, to one decimal: middle %.1f to %.1f, lowest %.1f, highest %.1f | average %.1f to %.1f'%(med(p,1)[0],med(p,1)[7],med(p,1).min(),med(p,1).max(),p.mean(1)[0],p.mean(1)[7]))
    for i,m in enumerate(M): r.setdefault((m['mode'],m['N'],m['setting'][0]),[]).append(1-2.*bits(z['fin_%d'%i],len(S)))
    n={k:sum(map(len,x)) for k,x in r.items()}; v={k:np.concatenate(x).mean(0) for k,x in r.items()}
    R=lambda md,N:np.hypot(v[(md,N,'X')],v[(md,N,'Y')]); ph=lambda md,N:np.degrees(np.arctan2(v[(md,N,'Y')],v[(md,N,'X')])); er=lambda md,N:np.degrees(1/np.sqrt(n[(md,N,'X')])/np.maximum(R(md,N),1e-6))
    def step(a,b,N):
        t4=wrap(ph(a,4)-ph(b,4)); t=t4 if N==4 else 2*t4+wrap(wrap(ph(a,8)-ph(b,8))-2*t4)
        return t/N,np.hypot(er(a,N),er(b,N))/N
    wired=np.array([any(q in E for q in NB[s]) for s in S]); worst=np.array([max([p[:,E.index(q)].max() for q in NB[s] if q in E] or [np.nan]) for s in S]); t,e=step('M0','D0',8)
    for top in (1,2): k=wired&(worst<top); big=k&(abs(t)>3*e); print('  neighbors wired only to pulsed qubits that read excited under %d in 100 at every one of the eight pulses: %d, middle turn %.2f degrees a pulse (%.2f to %.2f). %d turn by more than three errors, %d of them the usual way. Largest %s'%((top,k.sum(),med(t[k]))+ci(t[k])+(big.sum(),(t[big]<0).sum(),', '.join('q%d %.1f (error %.1f)'%(S[i],t[i],e[i]) for i in sorted(np.where(k)[0],key=lambda i:-abs(t[i]))[:3]))))
    print('  no pulse, started excited against started low')
    for lab,w in (('wired to one',wired),('no wire',~wired)):
        print('    %s, middle turn to one decimal: %.1f after 4 steps, %.1f after 8'%(lab,abs(med(step('D1','D0',4)[0][w])),abs(med(step('D1','D0',8)[0][w]))))
        for N in (4,8): t1,_=step('D1','D0',N); q=(R('D1',N)/R('D0',N))[w]; print('    %-12s %d steps, %d neighbors: turn %.2f degrees a step (%.2f to %.2f), coherence kept %.3f (%.3f to %.3f)'%((lab,N,w.sum(),med(t1[w]))+ci(t1[w])+(med(q),)+ci(q)))
    t1,_=step('D1','D0',8); print('    all %d together, 8 steps: %.2f degrees a step'%(len(S),med(t1)))
