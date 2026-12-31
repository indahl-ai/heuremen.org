# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
def pairs(run,c,k):
    ""
    d=A+run+'/'; j=json.load(open(d+'pairsjob_ibm_%s_copy%d.json'%(c,k))); z=np.load(d+'pairsraw_ibm_%s_copy%d.npz'%(c,k)); P=j['pairs']; S=[q for p in P for q in p]+list(j['singles']); n=2*len(P)
    cal={m['state']:i for i,m in enumerate(j['meta']) if m['arm']=='CAL'}; c0,c1=[z['c_%d'%cal[x]][:,S].mean(0) for x in '01']; ax=c1-c0; C={}
    for i,m in enumerate(j['meta']):
        if m['arm']=='P': v=np.where(((z['fin_%d'%i]-c0)*np.conj(ax)).real/abs(ax)**2>.5,-1.,1.); C[m['mode'],m['N'],m['K'],m['setting']]=(v[:,0:n:2]*v[:,1:n:2]).mean(0)
    return P,lambda md,N:((C[md,N,39,'XX']-C[md,N,39,'YY'])+1j*(C[md,N,39,'XY']+C[md,N,39,'YX']))/2
rms=lambda v:float(np.sqrt(np.mean(np.square(v))))
if __name__=='__main__':
    med=np.median; every=[]; clear=[]; cnt=[]; share={}
    print('Twice the turn at two pulses against the turn at four. The turn at four is read on the side nearest the call.')
    for c in ('fez','kingston','marrakesh'):
        for run in ('control_run','pairs_repeat'):
            for k in (0,1):
                P,s=pairs(run,c,k); D,M=s('D',4),s('M',4); r2,r4=s('M',2)/s('D',2),M/D; call=2*np.degrees(np.angle(r2)); seen=call+wrap(np.degrees(np.angle(r4))-call); low=np.minimum(abs(D),abs(M)); ok=low>.1
                cor=lambda i:float(np.corrcoef(call[i],seen[i])[0,1]); a,b=cor(ok|True),cor(ok); every.append(a); clear.append(b); cnt.append(int(ok.sum())); share.setdefault(c,[]).append((abs(r4-r2**2),abs(r4-1),abs(M-D*r2**2),abs(M-D)))
                far=[('q%d-q%d'%tuple(P[i]),round(float(abs(seen-call)[i])),'signal %.2f'%low[i]) for i in np.argsort(-abs(seen-call))[:3]]
                print('  %s, %s, copy %d: every pair, 48, %.3f | %d pairs with more than 0.1 of full signal left after four pulses, %.3f | farthest off, degrees: %s'%(c,'21 October' if run=='control_run' else '22 October',k,a,ok.sum(),b,', '.join('%s %d %s'%f for f in far)))
    print('  over the 12 runs: every pair %.2f to %.2f | with more than 0.1 left, %.2f to %.2f on %d to %d of 48'%(min(every),max(every),min(clear),max(clear),min(cnt),max(cnt)))
    print('\nThe typical miss after four pulses, called from two, all 48 pairs in each of four runs')
    for c,v in share.items(): a=[med(np.concatenate([x[i] for x in v])) for i in range(4)]; print('  %s: as a share of the signal left after an equal wait, %.3f, and %.3f if the pulse did nothing | as a share of full signal, %.3f and %.3f'%((c,)+tuple(a)))
    print('\nLoss rates from 21 October, used on the single qubits of 22 October at 2, 4, 8 and 16 pulses, every qubit in')
    no=[]; zero=[]; free=[]; w=[]
    for c in ('fez','kingston','marrakesh'):
        S,E,r=control(c,39); L=lambda r,md,N:np.hypot(r[md,N,'X'][0],r[md,N,'Y'][0]); n=r['M',2,'X'][1]
        R={N:L(r,'M',N)/L(r,'D',N) for N in (2,4,8)}; W={N:1/(1/(n*L(r,'M',N)**2)+1/(n*L(r,'D',N)**2)) for N in R}
        rate=-sum(W[N]*N*np.log(R[N]) for N in R)/sum(W[N]*N*N for N in R)
        j,z=load('dd_run','dd_ibm_'+c); t=read(z,j['meta'],156,lambda m:(m['mode'],m['N'],m['setting'][0]) if m['dd']=='off' else None); t={k:(v[0][list(S)],v[1]) for k,v in t.items()}
        for N in (2,4,8,16):
            D,M=L(t,'D',N),L(t,'M',N); no+=list(M-D); zero+=list(M-D*np.exp(-np.maximum(rate,0)*N)); f=M-D*np.exp(-rate*N); free+=list(f); w+=[(float(x*x),c,q,N) for x,q in zip(f,S)]
    print('  typical size of the miss, share of full signal: no loss %.3f | the loss rate, held at zero or above %.3f | gains allowed %.3f'%(rms(no),rms(zero),rms(free)))
    T=lambda v:np.concatenate([np.array(x).reshape(4,-1) for x in np.array_split(np.array(v),3)],1).T
    x,y=T(no),T(zero); g=np.random.default_rng(34); d=[rms(x[i])-rms(y[i]) for i in g.integers(0,len(x),(4000,len(x)))]; print('  what the loss rate gains, qubits redrawn: %.3f, 95 in 100 between %.3f and %.3f, on %d qubits'%((rms(no)-rms(zero),)+tuple(np.percentile(d,[2.5,97.5]))+(len(x),)))
    t=sum(x[0] for x in w); q={}
    for a,c,s,N in w: q[c,s]=q.get((c,s),0)+a/t
    print('  who carries the miss when gains are allowed: '+', '.join('%s q%d %.0f%%'%(k[0],k[1],100*v) for k,v in sorted(q.items(),key=lambda a:-a[1])[:4]))
