# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
from joint_fit import fit
lim=lambda p: 90. if p>=.5 else float(np.degrees(np.arcsin(p/(1-p))))
FALL={'fez':.0255,'kingston':.0219,'marrakesh':.0341}
if __name__=='__main__':
    for c in ('fez','kingston','marrakesh'):
        j,z=load('control_run','ibm_'+c); print('\n%s. A pulsed qubit that starts excited drops on %.2f pulses in 100, which allows %.1f degrees a pulse'%(c,100*FALL[c],lim(FALL[c])))
        for K,arm in ((10,'C'),(39,'S')):
            S,E,r=control(c,K); t,e=turn(r,8); k=abs(fit(r,2,.02)[0]) if K==39 else abs(t)/8; t=abs(t)/8; e=e/8; off=ch=n=0
            for i,m in enumerate(j['meta']):
                if m['arm']==arm and m['K']==K and m['mode']=='M' and m['N']==8: b=np.stack([bits(z['m%d_%d'%(h,i)],K) for h in range(8)]).astype(int); off=off+((b[1:]+b[:-1])>0).sum((0,1)); ch=ch+(b[1:]!=b[:-1]).sum((0,1)); n+=7*b.shape[1]
            off=dict(zip(E,off/n)); ch=dict(zip(E,ch/n)); d={l:links([l]) for l in E}; v=np.array(list(off.values())); print('  %d pulsed: off the lowest state on %.2f pulses in 100 for the typical one, %.2f for the worst (q%d); changes on %.2f and %.2f'%(K,100*np.median(v),100*v.max(),max(off,key=off.get),100*np.median(list(ch.values())),100*max(ch.values())))
            near=[min(E,key=lambda l:(d[l][q],l)) for q in S]; a=np.array([lim(off[l]) for l in near]); w=np.array([sum(lim(off[l]) for l in E if d[l][q]<=4 or sites(l,q)<4.01) for q in S])
            for nm,cap in (('the nearest pulsed qubit alone',a),('every pulsed qubit within four links or four sites, added up',w)): print('     limit from %s: %d of %d turn past it, %d of them by more than three errors'%(nm,(t>cap).sum(),len(S),(t-cap>3*e).sum()))
            if K==39: print('     past the limit for one that starts excited: %d of %d'%((k>lim(FALL[c])).sum(),len(S)))
            o=[i for i in np.argsort(-t) if t[i]-w[i]>3*e[i]]
            print('     '+'; '.join('q%d %.1f (%.1f), nearest q%d at %d link%s allows %.2f, all of them added up %.2f'%(S[i],t[i],e[i],near[i],d[near[i]][S[i]],'' if d[near[i]][S[i]]==1 else 's',a[i],w[i]) for i in o[:6]))
            if c=='kingston': i=S.index(91); print('     q91: %.1f degrees a pulse. Its nearest pulsed qubit is q%d, %d link%s away, which changes on %.2f pulses in 100 and is off its lowest state on %.2f. That allows %.2f degrees'%(t[i],near[i],d[near[i]][91],'' if d[near[i]][91]==1 else 's',100*ch[near[i]],100*off[near[i]],a[i])); i=S.index(146); print('     q146: %.1f degrees a pulse, error %.1f'%(t[i],e[i]))
