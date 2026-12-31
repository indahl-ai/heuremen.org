# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
med=np.median; g=np.random.default_rng(40); ci=lambda v:tuple(np.percentile([med(g.choice(v,len(v))) for _ in range(4000)],[2.5,97.5]))
def names(d,S,er,n=6):
    o=np.argsort(-d); return ', '.join('q%d %.2f'%(S[i],d[i]) for i in o[:n] if d[i]>3*er)
print('1.40: signal lost past an equal wait after eight pulses, every unread qubit in')
for run,cs in (('control_run',('fez','kingston','marrakesh')),('dose_repeat',('fez',))):
    for c in cs:
        for K in (1,10,39):
            S,E,r=control(c,K,run); L=lambda md:np.hypot(r[md,8,'X'][0],r[md,8,'Y'][0]); d=L('D')-L('M'); er=np.sqrt(2/r['M',8,'X'][1]); print('  %s, %s, %d pulsed: the middle one lost %.3f (%.3f to %.3f). Lost more than three errors: %d of %d. Gained: %d. Most: %s'%((c,'21 October' if run=='control_run' else 'repeat',K,med(d))+ci(d)+((d>3*er).sum(),len(d),(d<-3*er).sum(),names(d,S,er) or 'none')))
print('1.41: neighbors wired to a pulsed qubit, after eight pulses')
for c in ('fez','kingston','marrakesh'):
    j=json.load(open(A+'control_run/iqjob_ibm_%s.json'%c)); z=np.load(A+'control_run/iqraw_ibm_%s.npz'%c); M=j['meta']; E,S=j['E'],j['S']; C={}
    for i,m in enumerate(M):
        if m['arm']=='CAL': C.setdefault(m['state'],[]).append(z['c_%d'%i])
    c0,c1=[np.concatenate(C[k]) for k in '01']; m0,m1=c0.mean(0),c1.mean(0); ax=m1-m0; one=lambda x,q:((x-m0[q])*np.conj(ax[q])).real/abs(ax[q])**2>.5
    ln=[(k,[n for n,e in enumerate(E) if e in NB[q]]) for k,q in enumerate(S) if any(e in NB[q] for e in E)]; T={}; kept=[]
    for i,m in enumerate(M):
        if m['arm']!='S' or m['N']!=8: continue
        f=1-2.*one(z['fin_%d'%i],S); mid=np.zeros((len(f),len(E)),bool)
        if m['mode']=='M':
            for k in range(8): mid|=one(z['m%d_%d'%(k,i)],E)
        for k,p in ln:
            ok=~mid[:,p].any(1)
            for nm,w in (('every shot',np.ones(len(f),bool)),('clean shots',ok)): o=T.setdefault((nm,m['mode'],m['setting'][0],k),[0,0]); o[0]+=f[w,k].sum(); o[1]+=w.sum()
            if m['mode']=='M': kept.append(ok.mean())
    ks=[k for k,_ in ln]; Q=[S[k] for k in ks]; L=lambda nm,md:np.array([np.hypot(*(T[nm,md,s,k][0]/T[nm,md,s,k][1] for s in 'XY')) for k in ks]); print('  %s: clean shots are %.1f%% of the shots at the middle neighbor'%(c,100*med(kept)))
    for nm in ('every shot','clean shots'): d=L('every shot','D')-L(nm,'M'); er=np.sqrt(2/T['every shot','D','X',ks[0]][1]); print('     %s: the middle one lost %.3f (%.3f to %.3f). Lost more than three errors: %d of %d. Gained: %d. Most: %s'%((nm,med(d))+ci(d)+((d>3*er).sum(),len(d),(d<-3*er).sum(),names(d,Q,er))))
