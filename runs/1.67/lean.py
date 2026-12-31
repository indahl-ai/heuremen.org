# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,numpy as np
H=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/'); O=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'lean_21oct.json')))
P=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'lean_ibm_record.json')))
W=lambda x:(x+180)%360-180; bits=lambda a,n:np.unpackbits(a,axis=1)[:,::-1][:,:n]
def turns(K): a=np.degrees(np.angle(K[0,1]*np.conj(K[0,0]))); b=np.degrees(np.angle(K[1,1]*np.conj(K[1,0]))); return a/4,(2*a+W(b-2*a))/8
for c in('kingston','marrakesh'):
    Z=[]; I=[]
    for d in sorted(glob.glob(H+f'day_*_ibm_{c}')):
        S=json.load(open(d+'/job_clock.json'))['S']; C=np.load(d+'/raw_C.npz'); m=lambda k:(1-2.*bits(C[k],len(S))).mean(0)
        Z.append([[m(f'fin_{4*n+x}')+1j*m(f'fin_{4*n+2+x}') for x in(0,1)] for n in(0,1)]); I.append([P[c][os.path.basename(d)][str(q)] for q in S])
    Z=np.array(Z); I=np.array(I); o=np.array([O[c].get(str(q),np.nan) for q in S]); k=np.isfinite(o); n=len(Z)
    print(f'\n{c}: {n} days, {len(S)} neighbors. Lean on 21 October known for {k.sum()}. Middle size of the lean: IBM record {np.median(abs(I)):.3f}, 21 October {np.median(abs(o[k])):.3f}')
    print('  do the two agree? correlation %.2f; leans of 0.05 or more on 21 October: %d, same sign in the record %d'%(np.corrcoef(I.mean(0)[k],o[k])[0,1],(abs(o[k])>=.05).sum(),(np.sign(I.mean(0)[k])==np.sign(o[k]))[abs(o[k])>=.05].sum()))
    up={}; lo={}; RT=[]
    for nm,off in(('as read',np.zeros_like(I)),('IBM record out',I),('21 October lean out',np.tile(np.nan_to_num(o),(n,1)))):
        Y=Z-(off*(1+1j))[:,None,None,:]; K=Y.mean(0); a,b=turns(K); g=(abs(a)>=2)&(abs(a)<=14); r=b/a; R=np.random.default_rng(3); q=[np.median(R.choice(r[g],g.sum())) for _ in range(4000)]
        R=np.random.default_rng(2); D=[]
        for _ in range(1000): x,y=turns(Y[R.integers(0,n,n)].mean(0)); D.append(abs(y)-abs(x))
        e=(np.percentile(D,84,0)-np.percentile(D,16,0))/2; s=(abs(b)-abs(a))/e; sg=abs(K); odd=((sg[:,1]>1.05*sg[:,0])&(sg[:,1]-sg[:,0]>.03)).any(0)|(sg>1.02).any((0,1))
        low=(sg<.05).any((0,1)); RT.append(r); up[nm]=set(np.array(S)[(s>3)].tolist()); lo[nm]=set(np.array(S)[(s<-3)].tolist())
        print(f'\n  {nm}: {g.sum()} neighbors at 2 to 14 degrees, middle {np.median(r[g]):.3f} ({np.percentile(q,2.5):.3f} to {np.percentile(q,97.5):.3f}); all {len(S)}: {np.median(r):.3f}')
        print(f'    signal that cannot be (above 1, or more after pulses than after the wait): {odd.sum()} neighbors; a signal under 0.05 somewhere: {low.sum()}')
        for w,t in(('more',s>3),('less',s<-3)):
            z=np.where(t)[0]; z=z[np.argsort(-abs(s[z]))]; print(f'    {w} turn a pulse at 8 by three errors: {len(z)}. '+('; '.join('q%d %.1f to %.1f%s'%(S[i],a[i],b[i],' [cannot be]' if odd[i] else ' [almost no signal]' if low[i] else '') for i in z) or 'none'))
            y=z[~odd[z]&~low[z]]
            if len(y): print(f'      of these {len(y)} have a good signal; their change is {min(100*(r[y]-1)):.1f}% to {max(100*(r[y]-1)):.1f}%')
        for i in np.where(abs(s)>3)[0]: print('      signal of q%d, which turns %s: wait %.3f, %.3f | pulses %.3f, %.3f%s'%(S[i],'more' if s[i]>0 else 'less',sg[0,0,i],sg[1,0,i],sg[0,1,i],sg[1,1,i],' [cannot be]' if odd[i] else ' [almost no signal]' if low[i] else ''))
        for q in((121,147,130,131,125,127,112,116) if c=='kingston' else(96,41,130,113,61,65)): i=list(S).index(q); print('      q%d: %.1f to %.1f, %.1f errors | wait %.3f, %.3f | pulses %.3f, %.3f | IBM lean %.3f, 21 October %.3f'%(q,a[i],b[i],s[i],sg[0,0,i],sg[1,0,i],sg[0,1,i],sg[1,1,i],I.mean(0)[i],o[i]))
    v=list(up.values()); both=sorted(v[1]&v[2])
    for q in both: i=list(S).index(q); print('  rises by three errors with either lean out: q%d by %.1f%% and %.1f%%'%(q,*(100*(x[i]-1) for x in RT[1:])))
    print('\n  more by three errors in all three:',sorted(set.intersection(*v)) or 'none','| in both corrected readings:',sorted(v[1]&v[2]) or 'none'); v=list(lo.values()); print('  less by three errors in all three:',sorted(set.intersection(*v)) or 'none','| in both corrected readings:',sorted(v[1]&v[2]) or 'none')
