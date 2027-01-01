# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,json,numpy as np
A='~/repo/arxiv_one_readout/'; g=np.random.default_rng(76); w=lambda x:(x+180)%360-180
def bits(a,k): return (a[:,a.shape[1]-1-k//8]>>(k%8))&1
def turns(J,z,S,Ns,arm):
    T={}
    for N in Ns:
        p={}
        for md in 'DM':
            v={}
            for b in 'XY':
                ix=[i for i,m in enumerate(J['meta']) if m['N']==N and m['mode']==md and m['setting']==b*2 and m['copy'] in (0,1) and (arm is None or m['arm']==arm)]
                a=np.concatenate([z['fin_%d'%i] for i in ix]); v[b]=(np.array([(1-2.*bits(a,k)).mean() for k in range(len(S))]),len(a))
            r=np.hypot(v['X'][0],v['Y'][0]); p[md]=(np.degrees(np.arctan2(v['Y'][0],v['X'][0])),r,v['X'][1])
        e=np.degrees(np.sqrt(sum(1/(p[m][2]*p[m][1]**2) for m in 'DM'))); T[N]=(w(p['M'][0]-p['D'][0]),e,np.minimum(p['M'][1],p['D'][1])>5/np.sqrt(p['M'][2]))
    return T
def fit(x,k,s): return (x*k/s**2).sum()/(k*k/s**2).sum()
def ci(x,k,s): return np.quantile([fit(x[i],k[i],s[i]) for i in (g.integers(0,len(x),len(x)) for _ in range(2000))],[.025,.975])
R={}
for c in ('fez','kingston','marrakesh'):
    J1=json.load(open(A+'deciding_runs/job_count_ibm_%s.json'%c)); z1=np.load(A+'deciding_runs/raw_count_ibm_%s.npz'%c); J2=json.load(open(A+'control_run/job_ibm_%s.json'%c)); z2=np.load(A+'control_run/raw_ibm_%s.npz'%c)
    S=J1['info']['S']; assert S==J2['S'] and J1['info']['E']==J2['E']; S=np.array(S); E=set(J2['E'])
    a=turns(J1,z1,S,(1,3,9),None); b=turns(J2,z2,S,(2,4,8),'S')
    T3=3*a[1][0]+w(a[3][0]-3*a[1][0]); k1=T3/3; T4=2*b[2][0]+w(b[4][0]-2*b[2][0]); k2=T4/4
    x1=(3*a[1][0]-T3)/2; s1=np.hypot(3*a[1][1],a[3][1])/2; x2=2*b[2][0]-T4; s2=np.hypot(2*b[2][1],b[4][1]); ok=a[1][2]&a[3][2]&b[2][2]&b[4][2]
    p=json.load(open(A+'length_run/backend_properties_ibm_%s.json'%c)); nb={}
    for q in p['gates']:
        if len(q['qubits'])==2: u,v=q['qubits']; nb.setdefault(u,set()).add(v); nb.setdefault(v,set()).add(u)
    near=np.array([bool(nb.get(int(q),set())&E) for q in S]); big=np.abs(k1)+np.abs(k2)>4; same=np.sign(k1)==np.sign(k2)
    print('\n%s | %d names, faint in some reading: %s | the two runs\' turn a flash agree: rank %.2f'%(c,len(S),['q%d'%q for q in S[~ok]],np.corrcoef(np.argsort(np.argsort(k1[ok])),np.argsort(np.argsort(k2[ok])))[0,1]))
    for lab,x,k,s in (('1 flash x3 vs 3',x1,k2,s1),('2 flashes x2 vs 4',x2,k1,s2)):
        for nm,m in (('all in',ok),('clear turners',ok&big&same),('wired to lit',ok&big&same&near),('not wired',ok&big&same&~near)):
            if m.sum()<5: print('  %s, %s: n=%d'%(lab,nm,m.sum())); continue
            y=x[m]*np.sign(k[m]); print('  %-18s %-13s n=%3d first-flash extra %+.3f of a flash [%+.3f, %+.3f] | bigger first %d, smaller %d; past 2 err %d and %d'%(lab,nm,m.sum(),fit(x[m],k[m],s[m]),*ci(x[m],k[m],s[m]),(y>0).sum(),(y<0).sum(),(y>2*s[m]).sum(),(y<-2*s[m]).sum()))
        m=ok&big&same; print('     plants:',', '.join('%.1f reads %.2f [%.2f, %.2f]'%((d,)+tuple(np.quantile([fit(k[m]*d+g.normal(0,s[m]),k[m],s[m]) for _ in range(400)],[.5,.025,.975]))) for d in (0,.2)))
    o=np.argsort(-np.abs(k1+k2)*ok*same)[:16]; print('  by name (turn a flash count/control | extra, in degrees, count run, control run, +: bigger first):\n   '+'; '.join('q%d %+.1f/%+.1f | %+.1f(%.1f) %+.1f(%.1f)'%(S[j],k1[j],k2[j],x1[j]*np.sign(k1[j]),s1[j],x2[j]*np.sign(k2[j]),s2[j]) for j in o))
    y1=x1*np.sign(k2)/s1; y2=x2*np.sign(k1)/s2; m=ok&same&big; r=np.corrcoef(np.argsort(np.argsort(y1[m])),np.argsort(np.argsort(y2[m])))[0,1]; both=m&(y1>1.5)&(y2>1.5); no=m&(y1<-1.5)&(y2<-1.5); print('  do the two runs name the same qubits? rank %.2f; extra past 1.5 err in both: %s; short in both: %s'%(r,['q%d'%q for q in S[both]],['q%d'%q for q in S[no]]))
