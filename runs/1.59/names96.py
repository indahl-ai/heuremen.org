# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import io,contextlib,sys,numpy as np
with contextlib.redirect_stdout(io.StringIO()): import count96 as c
import json
for chip in('ibm_fez','ibm_kingston'):
    P,J,K,M=c.load(chip); Q=np.array(P['watch']); wired=np.isin(Q,P['wired']); W=np.array(P['weights']); p,C,Lr,Lw,se=c.losses(K); d=Lr-Lw; good=np.isfinite(d)&(np.minimum(C['read'],C['wait'])>.05); ix=np.where(wired&good)[0]
    print('\n==',chip,'read next to each: from the plan; T1 in microseconds from IBM\'s record that day')
    z=d/se; loud=sorted(np.where(good&(abs(z)>3))[0],key=lambda i:-abs(z[i]))
    for i in loud:
        R=[c.losses(K,[k]) for k in range(4)]
        print('q%d %s T1 %.0f | loss with the wait %.2f, with readouts %.2f | %+.0f%% , %.1f of its own errors | kept in 1, wait by round %s readouts %s | from 0, wait %s readouts %s'%(Q[i],'wired' if wired[i] else 'not wired',P['t1'][i],Lw[i],Lr[i],100*d[i]/Lw[i],z[i],(K['wait',1][:,i]/10).tolist(),(K['read',1][:,i]/10).tolist(),(K['wait',0][:,i]/10).tolist(),(K['read',0][:,i]/10).tolist()))
    for out in([],[145],[int(Q[i]) for i in loud]):
        jx=np.array([i for i in ix if Q[i] not in out]); f=lambda s:c.pooled(d,Lw,W,s); a=c.boot(f,jx,1); print('wired without',out or 'nothing left out',': %d qubits %+.2f%% (%+.2f to %+.2f)'%(len(jx),100*f(jx),100*a[1][0],100*a[1][1]))
    g=np.random.default_rng(5); n=0; m=[]

    a=c.losses({k:v[[0,3]] for k,v in K.items()}); b=c.losses({k:v[[1,2]] for k,v in K.items()})
    vv=lambda L,x:(L[0][x,1]*(1-L[0][x,1])+L[0][x,0]*(1-L[0][x,0]))/2000/L[1][x]**2
    e=np.sqrt(vv(a,'wait')+vv(b,'wait')); q=(a[3]-b[3])/e; print('the wait arm against itself, rounds 1 and 4 against 2 and 3: past 3 errors',[(int(Q[i]),round(float(q[i]),1)) for i in np.where(good&(abs(q)>3))[0]],'of',good.sum())
    e=np.sqrt(vv(a,'read')+vv(b,'read')); q=(a[2]-b[2])/e; print('the readout arm against itself, the same way:',[(int(Q[i]),round(float(q[i]),1)) for i in np.where(good&(abs(q)>3))[0]])
