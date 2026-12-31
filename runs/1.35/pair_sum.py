# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
from joint_fit import fit
med=np.median; g=np.random.default_rng(32)
rng=lambda v:tuple(np.percentile([med(g.choice(v,len(v))) for _ in range(4000)],[2.5,97.5]))
if __name__=='__main__':
    for run,cs in (('headline_run',('fez','kingston','marrakesh')),('entangle_run',('marrakesh',))):
        for c in cs:
            S,E,r=control(c,39); k,e=fit(r,0); K={q:(k[i],e[i]) for i,q in enumerate(S)}; j,z=load(run,'ibm_'+c); P=j['pairs']; n=2*len(P); C={}; shots=j['shots']
            for i,m in enumerate(j['meta']): b=1-2.*bits(z['fin_%d'%i],n); C[m['mode'],m['N'],m['setting']]=(b[:,0::2]*b[:,1::2]).mean(0)
            s=lambda md,N:((C[md,N,'XX']-C[md,N,'YY'])+1j*(C[md,N,'XY']+C[md,N,'YX']))/2
            a,b=[np.array([K[p[x]][0] for p in P]) for x in (0,1)]; er=np.array([np.hypot(K[p][1],K[q][1]) for p,q in P])
            for N in (8,16):
                if ('M0',N,'XX') not in C: continue
                D,M=s('D',N),s('M0',N); t=np.degrees(np.angle(M/D)); miss=abs(wrap(t-N*(a+b))); ok=(abs(D)>.15)&(er*N<20); al=np.arange(len(P)); o=al[ok]
                one=[med(abs(wrap(t[o]-N*(a[o]+b[g.permutation(o)])))) for _ in range(1000)]; both=[med(abs(wrap(t[o]-N*(a+b)[g.permutation(o)]))) for _ in range(1000)]
                print('%s, %s, %d pulses\n   all 48 pairs: miss %.1f (%.1f to %.1f), no turn %.1f\n   %d pairs with more than 0.15 of full signal left and both qubits read well alone: miss %.1f (%.1f to %.1f), no turn %.1f, one partner swapped %.1f, another pair\'s whole call %.1f'%((run.replace('headline_run','first run').replace('entangle_run','second run'),c,N,med(miss))+rng(miss)+(med(abs(t)),len(o),med(miss[o]))+rng(miss[o])+(med(abs(t[o])),med(one),med(both))))
