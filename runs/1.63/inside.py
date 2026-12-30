# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Where inside the pulse does the push land? 22 Oct echo run: two flips inside every pulse window (quarter, half, quarter; from dd.py), so the turn left = outer quarters less the middle half. All 351 neighbors in. After the data.
s = turn left a pulse / turn a pulse with no flip, one line through zero for each processor (every neighbor, weighted by its error). s = 0: even push. s under 0: heavier in the middle. s over 0: heavier in the outer quarters. Middle share = (1 - s)/2.
Slopes from 2, 4, 8 (every slope tried, so laps don't matter); 16 kept out, then foretold. 95% from redrawing neighbors, 2,000, seeds 1 and 2. Names dealt out beside it. Tail left over after a window counts in the next pulse's outer quarter."""
import json,os,numpy as np
H=os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-22-dd-run/'); print(__doc__); NN=(2,4,8); G=np.arange(-90,90,.05); w=lambda x:(x+180)%360-180
for c in ('fez','kingston','marrakesh'):
    J=json.load(open(H+f'job_dd_ibm_{c}.json')); z=np.load(H+f'raw_dd_ibm_{c}.npz'); S=np.array(J['info']['S']); T={}
    for d in ('off','on'):
        for N in (2,4,8,16):
            V=[]
            for md in 'MD':
                o=[]
                for s in ('XX','YY'): a=np.concatenate([np.unpackbits(z[f'fin_{i}'],axis=1)[:,::-1][:,S] for i,m in enumerate(J['meta']) if (m['dd'],m['mode'],m['N'],m['setting'])==(d,md,N,s)]); o.append(1-2*a.mean(0))
                V.append(o[0]+1j*o[1])
            m,b=V; T[d,N]=(np.degrees(np.angle(m*np.conj(b))),np.degrees(np.sqrt((1/np.maximum(abs(m),.02)**2+1/np.maximum(abs(b),.02)**2)/len(a))))
    def sl(d): C=sum(np.cos(np.radians(T[d,N][0][:,None]-N*G[None]))/T[d,N][1][:,None]**2 for N in NN); return G[C.argmax(1)],1/np.sqrt(sum(N*N/T[d,N][1]**2 for N in NN))
    a,ea=sl('off'); b,eb=sl('on'); fit=lambda i,b=b:np.sum(a[i]*b[i]/eb[i]**2)/np.sum(a[i]**2/eb[i]**2); I=np.arange(len(S)); s=fit(I); ci=[]
    for sd in (1,2): g=np.random.default_rng(sd); ci.append('%+.3f to %+.3f'%tuple(np.percentile([fit(g.integers(0,len(I),len(I))) for _ in range(2000)],[2.5,97.5])))
    g=np.random.default_rng(3); dl=[]
    for _ in range(2000): p=g.permutation(len(I)); dl.append(np.sum(a*b[p]/eb[p]**2)/np.sum(a**2/eb[p]**2))
    big=np.abs(a)>3; r=b[big]/a[big]; miss=w(T['on',16][0]-16*s*a); m0=w(T['on',16][0])
    out=I[big][np.abs((b[big]-s*a[big])/eb[big])>4]
    print('%-9s s %+.3f (%s; seed 2 %s), names dealt out %+.3f to %+.3f | middle half holds %.1f%% | %d neighbors over 3 degrees a pulse: s below 0 on %d, above on %d, middle %+.3f | 16 pulses kept out: typical miss %.1f, if even %.1f'%(c,s,*ci,*np.percentile(dl,[2.5,97.5]),50*(1-s),big.sum(),(r<0).sum(),(r>0).sum(),np.median(r),np.median(abs(miss)[big]),np.median(abs(m0)[big])))
    print('   off that line by 4 errors: '+', '.join('q%d (turn %+.1f, left %+.2f, s %+.2f)'%(S[i],a[i],b[i],b[i]/a[i]) for i in out))
