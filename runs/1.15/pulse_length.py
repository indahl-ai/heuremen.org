# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
from joint_fit import fit
import itertools
RUN={'kingston':(('length_run','first run'),('length_repeat','second run'),('length_repeat/r2/kingston','third run')),'marrakesh':(('length_run','first run'),),'fez':(('length_run','first run'),('length_repeat/r2/fez','second run'))}
def boot(v,n=4000): g=np.random.default_rng(5); return np.percentile(np.median(v[g.integers(0,len(v),(n,len(v)))],1),[2.5,97.5])
near=lambda t,call: t+360*np.round((call-t)/360)
R={}; own=[]; same=[]
for c,runs in RUN.items():
    S,E,r=control(c,39); t2,e2=turn(r,2); k,_=fit(r,2); print('\n'+c)
    for d,nm in runs:
        if not os.path.exists(A+d+'/raw_ibm_%s.npz'%c): print('  %s: its raw file is not in this folder. It is in our public archive, see archive.text'%nm); continue
        j,z=load(d,'ibm_'+c); assert list(j['S'])==list(S); us={L:j['L_dt'][L]*j['dt']*1e6 for L in ('L1','L2')}
        x={L:read(z,j['meta'],len(S),lambda m:(m['mode'],m['N'],m['basis'][0]) if m['arm']=='S' and m['length']==L else None) for L in us}; print('  %s, pulses of %.3f and %.3f microseconds, the shorter one %.2f as long'%(nm,us['L1'],us['L2'],us['L2']/us['L1']))
        for N in (4,8):
            a,ea=turn(x['L1'],N); b,eb=turn(x['L2'],N); R[c,nm,N]=a,ea,b,eb; pick=(abs(t2)>3*e2)&(ea<12)&(eb<12)&(abs(t2/2*N)<150); call=t2/2*N; A1=near(a,call); B1=near(b,.8*A1); q=(B1/A1)[pick]; less=(np.sign(call)*(A1-B1)>0)[pick]
            A2=near(a,k*N); B2=near(b,.8*A2); w=np.sign(k)
            print('     %d pulses: typical own share %.2f (%.2f to %.2f) on the %d picked, less with the shorter pulse on %d of them and more on %d | middle turn of all %d: %.2f and %.2f degrees a pulse, ratio %.2f | all %d, sum of turns the usual way: ratio %.2f'%(N,np.median(q),*boot(q),pick.sum(),less.sum(),(~less).sum(),len(S),np.median(a)/N,np.median(b)/N,np.median(b)/np.median(a),len(S),(w*B2).sum()/(w*A2).sum()))
            if c=='kingston': own.append(np.median(q))
            if c=='kingston' and N==4 and d=='length_run': print('        '+', '.join('q%d %.2f'%(S[i],B1[i]/A1[i]) for i in np.where(pick)[0]))
    runs=[x for x in runs if (c,x[1],4) in R]
    for (_,p),(_,q_) in itertools.combinations(runs,2):
        for L in (0,2):
            for N in (4,8):
                a,ea,b,eb=*R[c,p,N][L:L+2],*R[c,q_,N][L:L+2]; pick=(abs(t2)>3*e2)&(ea<12)&(eb<12)&(abs(t2/2*N)<150); A1=near(a,t2/2*N); v=(near(b,A1)/A1)[pick]; print('  same length twice, %s pulse, %s against %s, %d pulses: typical own share %.2f (%.2f to %.2f) on %d'%('longer' if L==0 else 'shorter',q_,p,N,np.median(v),*boot(v),len(v)))
                if c=='kingston': same.append(np.median(v))
print('\nkingston, shorter against longer: %.2f to %.2f in %d readings from three runs. Same length against same length: %.2f to %.2f in %d comparisons, so never more than %.2f from equal'%(min(own),max(own),len(own),min(same),max(same),len(same),max(abs(x-1) for x in same)))
