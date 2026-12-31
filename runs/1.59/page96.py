# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): import count96 as c
for chip in('ibm_fez','ibm_kingston'):
    P,J,K,M=c.load(chip); Q=np.array(P['watch']); wired=np.isin(Q,P['wired']); W=np.array(P['weights']); p,C,Lr,Lw,se=c.losses(K); d=Lr-Lw; good=np.isfinite(d)&(np.minimum(C['read'],C['wait'])>.05); f=lambda i:c.pooled(d,Lw,W,i)
    print('\n'+chip,'read qubits',len(P['read']),'| left out, too faint:',Q[~good].tolist())
    sets=[('wired',wired&good),('not wired',~wired&good)]+([('wired without q145',wired&good&(Q!=145))] if chip=='ibm_kingston' else [])
    for n,s in sets:
        ix=np.where(s)[0]; r=c.boot(f,ix,1)[1]; shot=np.sqrt((W[ix]**2*se[ix]**2).sum())/(W[ix]*Lw[ix]).sum()
        print('%s: %d qubits, extra loss %.2f%% (%.2f to %.2f from redrawing the qubits), in one decimal %.1f (%.1f to %.1f); from shots alone, 1.96 errors, %.1f to %.1f'%(n,len(ix),100*f(ix),100*r[0],100*r[1],100*f(ix),100*r[0],100*r[1],100*(f(ix)-1.96*shot),100*(f(ix)+1.96*shot)))
    up=p['read',0]-p['wait',0]; ix=np.where(wired)[0]; r=c.boot(lambda i:up[i].mean(),ix,1)[1]; print('wired, started in the lower state, found in the upper one more often by %.2f in 100 (%.2f to %.2f)'%(100*up[ix].mean(),100*r[0],100*r[1]))
    s=wired&np.isfinite(d); ix=np.where(s)[0]; print('wired, faint ones put back (%s): %d qubits, extra loss %.2f%%'%(', '.join('q%d'%q for q in Q[s&~good]),len(ix),100*f(ix)))
    ix=np.where(wired&good)[0]; g=np.random.default_rng(7); D=f(ix); e=np.std([f(g.choice(ix,len(ix))) for _ in range(4000)]); w=np.where(wired)[0]; E=up[w].mean(); u=np.std([up[g.choice(w,len(w))].mean() for _ in range(4000)])
    print("Bernd's lines, set before the run: extra loss seen if over 3 errors, it is %.1f, %s | 2%% ruled out if loss plus 3 errors is under 2%%, it is %.2f%%, %s | extra filling seen if over 3 errors, it is %.1f, %s"%(D/e,'YES' if D>3*e else 'NO',100*(D+3*e),'YES' if D+3*e<.02 else 'NO',E/u,'YES' if E>3*u else 'NO'))
    if chip=='ibm_kingston':
        i=list(Q).index(145); print('q145: kept its upper state %.0f in 100 after waiting, %.0f after the readouts; lost %.1f times as much'%(K['wait',1][:,i].mean()/10,K['read',1][:,i].mean()/10,Lr[i]/Lw[i]))
