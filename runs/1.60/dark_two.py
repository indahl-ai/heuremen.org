# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np,dark as K
S={'kingston':[1191,1192,1193,1201,1202,1203],'pittsburgh':[1281,1282,1283]}
base=K.run
def boot(T,l):
    f=lambda I:(T[I]*l[I]).sum(-1)/(T[I]**2).sum(-1); return [tuple(np.percentile(f(np.random.default_rng(s).integers(0,len(T),(4000,len(T)))),[2.5,97.5]).round(3).tolist()) for s in(1,2)]
for ch,rs in S.items():
    X=[base(ch,r) for r in rs]; rd=set().union(*[x['rd'] for x in X]); q=[n for n in X[0]['q'] if n not in rd]; at=lambda x,v:np.array([v[x['q'].index(n)] for n in q]); sep=np.min([at(x,x['sep']) for x in X],0); ok=sep>=3
    print(f"\n{ch}: {len(rs)} runs, pulse counts {[x['ks'] for x in X]}, {len(q)} neighbors never read, unreadable {[n for n,o in zip(q,ok) if not o]}")
    G=lambda k:np.array([at(x,x[k][0])[ok] for x in X]); n=np.array(q)[ok]; T=G('turn').mean(0); D=G('dark').mean(0); L=G('lit'); I=L.mean(0); own=L-G('dark'); l=own.mean(0); se=own.std(0,ddof=1)/np.sqrt(len(rs)); sh=np.median([np.hypot(at(x,x['dark'][1]),at(x,x['lit'][1]))[ok] for x in X],0)/np.sqrt(len(rs)); e=np.maximum(se,sh)
    ar=np.min([at(x,x['arrow'])[ok] for x in X],0); fl=5/np.sqrt(4096)
    near=np.array([min(K.dist(a).get(int(m),99) for a in rd) for m in n]); print('  links to the nearest pulsed qubit:',{int(k):int((near==k).sum()) for k in sorted(set(near))})
    w=near==1; print(f'  WIRED, {w.sum()} names: middle size of up-less-down, dark {np.median(abs(D[w])):.2f}, lit {np.median(abs(I[w])):.2f}, lit less dark {np.median(abs(l[w])):.2f} deg a pulse; lit against dark, correlation {np.corrcoef(D[w],I[w])[0,1]:+.3f}')
    for lab,m in(('all readable',np.ones(len(n),bool)),('wired',w),('not wired',~w),('arrow .25 or more in every arm',ar>=.25),('arrow under .25 somewhere',ar<.25)):
        if (abs(T[m])>2).sum()<3: print(f'  {lab}: under 3 names turn 2 deg or more'); continue
        rng=np.random.default_rng(5); p={b:round(float((T[m]*(b*T[m]+rng.normal(0,e[m]))).sum()/(T[m]**2).sum()),2) for b in(0,.5,1)}; print(f'  {lab}, {m.sum()} names: b = {(T[m]*l[m]).sum()/(T[m]**2).sum():+.3f}, 95% {boot(T[m],l[m])}; plants {p}')
    for j in np.argsort(-abs(T)):
        if abs(T[j])>2 or abs(l[j])>4*e[j]: print(f"    q{n[j]:<4}{near[j]} links: turn {T[j]:+6.2f}  dark {D[j]:+6.2f}  lit {I[j]:+6.2f}  light's own {l[j]:+5.2f} (width {e[j]:.2f}), shortest arrow {ar[j]:.2f}{'  <-- over 4 widths' if abs(l[j])>4*e[j] else ''}  runs {own[:,j].round(1).tolist()}")
