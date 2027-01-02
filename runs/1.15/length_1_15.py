# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
from importlib import import_module
RUN={'kingston':('length_run','length_repeat','length_repeat/r2/kingston'),'marrakesh':('length_run',),'fez':('length_run','length_repeat/r2/fez')}
near=lambda t,c:t+360*np.round((c-t)/360)
for c,runs in RUN.items():
    S,H0=control(c); k21,_,e21,_=fit({N:angle(H0,N) for N in(2,4,8)}); t2,e2=angle(H0,2)
    for d in runs:
        J=json.load(open(A+d+'/job_ibm_%s.json'%c)); assert J['S']==S; Z=np.load(A+d+'/raw_ibm_%s.npz'%c); us={L:J['L_dt'][L]*J['dt']*1e6 for L in('L1','L2')}; H={L:arms(J,Z,len(S),lambda m:(m['mode'],m['N'],m['basis'][0]) if m['arm']=='S' and m['length']==L else None) for L in us}
        K={L:fit({N:angle(H[L],N) for N in(4,8)},45)[0] for L in us}; r=lambda a,b,s:np.sort(np.percentile([np.median(b[i])/np.median(a[i]) for i in np.random.default_rng(s).integers(0,len(S),(4000,len(S)))],[2.5,97.5])); a,b=K['L1'],K['L2']
        print('\n%s %s, pulses %.3f and %.3f microseconds, %.2f as long: middle turn %.2f and %.2f, ratio %.2f (%.2f to %.2f; second seed %.2f to %.2f)'%(c,d,us['L1'],us['L2'],us['L2']/us['L1'],-np.median(a),-np.median(b),np.median(b)/np.median(a),*r(a,b,1),*r(a,b,2)))
        for N in(4,8):
            (x,ex),(y,ey)=angle(H['L1'],N),angle(H['L2'],N); p=(abs(t2)>3*e2)&(ex<12)&(ey<12); out=[]
            for nm,cut,call in(('as filed, turns called past 150 degrees left out',p&(abs(t2/2*N)<150),t2/2*N),('those back in',p,k21*N),('all 117',p|True,k21*N)): u=near(x,call); v=near(y,.8*u); out.append('%s %.2f on %d, less on %d'%(nm,np.median((v/u)[cut]),cut.sum(),(abs(v)<abs(u))[cut].sum()))
            print('   %d pulses alone: ratio of the middle turns %.2f | neighbor by neighbor:'%(N,np.median(y)/np.median(x)),'; '.join(out))
