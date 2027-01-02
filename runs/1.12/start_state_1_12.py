# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
def far(E):
    nb=collections.defaultdict(set)
    for r in range(8):
        for c in range(15): nb[20*r+c].add(20*r+c+1); nb[20*r+c+1].add(20*r+c)
        if r<7:
            for k in range(4):
                q=20*r+16+k; c=4*k+3 if r%2==0 else 4*k+1
                for a in(20*r+c,20*(r+1)+c): nb[a].add(q); nb[q].add(a)
    d={q:0 for q in E}; L=list(E)
    for u in L:
        for v in nb[u]:
            if v not in d: d[v]=d[u]+1; L.append(v)
    return d
for c in('fez','kingston','marrakesh'):
    J=json.load(open(A+'deciding_runs/job_excitation_ibm_%s.json'%c)); S=J['info']['S']; H=arms(J,np.load(A+'deciding_runs/raw_excitation_ibm_%s.npz'%c),len(S),lambda m:(m['mode'],m['N'],m['setting'][0])); D={}
    for N in(4,8): (a,ea),(b,eb)=angle(H,N,'M1','D1'),angle(H,N,'M0','D0'); D[N]=(wrap(a-b),np.hypot(ea,eb))
    k,m,e,h=fit(D,45); z=fit({N:angle(H,N,'M0','D0') for N in(4,8)},45)[0]; print('%s: turn smaller when started in 1 by %s | counting error alone %s | middle turn started in 0 %.2f | past 3 errors: smaller %d, larger %d of %d'%(c,med(k),med(fit(D,45,.001)[0]),-np.median(z),(k>3*e).sum(),(k<-3*e).sum(),len(S)))
    print('   clearly smaller: '+', '.join('q%d %.1f'%(S[i],k[i]) for i in np.argsort(-k) if k[i]>3*e[i])); print('   clearly larger: '+', '.join('q%d %.1f'%(S[i],-k[i]) for i in np.argsort(k) if k[i]<-3*e[i]))
    d=far(J['info']['E']); w=np.array([d[q]>1 for q in S]); print('   no wire to a pulsed qubit, %d neighbors, all %s links out: smaller by %s | clearly smaller %d, clearly larger %d'%(w.sum(),sorted({d[q] for q in S if d[q]>1}),med(k[w]),(k[w]>3*e[w]).sum(),(k[w]<-3*e[w]).sum()))
    if c=='fez':
        i=S.index(33)
        for n,l,dk in(('0','M0','D0'),('1','M1','D1')):
            T={N:angle(H,N,l,dk) for N in(4,8)}; r,mm,ee,_=fit(T,45); print('   q33, %d link from a pulsed qubit, started in %s: turn %.1f a pulse, error %.1f, misfit %.1f | angle after 4 and 8 pulses %s | signal after 8 pulses %.2f'%(d[33],n,-r[i],ee[i],mm[i],[int(round(-T[N][0][i])) for N in(4,8)],abs(H[l,8][0][i])))
for c in('fez','kingston','marrakesh'):
    S,H=control(c); S2,H2=first(c)
    if c=='fez': print('fez q33 on 21 October, started in 0, 2, 4 and 8 pulses: control run %.1f, readout against idle %.1f'%tuple(abs(fit({N:angle(h,N) for N in(2,4,8)})[0][s.index(33)]) for s,h in((S,H),(S2,H2))))
