# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np,sys
D=sys.argv[1].rstrip('/')+'/'; Q=[21,154,11,149,109,89]; k=np.arange(1,64); T={'A0':1.444,'A1':5.444}; P={}; M={}
for a in T:
    x=np.load(D+a+'.npz')['r'].astype(np.float32); P[a]=(x[:,:,:,:-1]*x[:,:,:,1:]).mean(1).astype(float); M[a]=x.mean(1).astype(float)
    print(a,'every',T[a],'microseconds:',x.shape[0],'settings x',x.shape[1],'shots x',x.shape[2],'qubits x',x.shape[3],'readouts')
def link(a,i): m=M[a][i].mean(0); return P[a][i].mean(0)-m[:,:-1]*m[:,1:]
def stat(f,s):
    sf,cf=np.polyfit(k,f,1); ss,cs=np.polyfit(k,s,1); w=lambda v,c:v[c-6:c+5].mean()
    return np.array([w(f,50),w(s,50),w(f,45),w(s,12),sf,ss,ss/sf,ss-sf])
N=['link near readout 50, fast run','link near readout 50, slow run','link near 65 microseconds, fast run (readout 45)','link near 65 microseconds, slow run (readout 12)','growth per readout, fast','growth per readout, slow','growth per readout, slow over fast','growth per readout, slow less fast']
al=lambda a:np.arange(len(P[a])); full={a:link(a,al(a)) for a in P}
def draws(seed,n=2000,src=None):
    g=np.random.default_rng(seed); src=src or {a:al(a) for a in P}; out=[]
    for _ in range(n):
        F,Sl=(link(a,src[a][g.integers(0,len(src[a]),len(src[a]))]) for a in ('A0','A1'))
        out.append([stat(F.mean(0),Sl.mean(0))]+[stat(F[q],Sl[q]) for q in range(6)])
    return np.array(out)
B,B2=draws(30),draws(31); lo,hi=np.percentile(B,[2.5,97.5],axis=0); l2,h2=np.percentile(B2,[2.5,97.5],axis=0); base=stat(full['A0'].mean(0),full['A1'].mean(0))
print('\nALL SIX QUBITS TOGETHER')
for j,n in enumerate(N): print('  %-50s %.5f (%.5f to %.5f)  second seed (%.5f to %.5f)'%(n,base[j],lo[0,j],hi[0,j],l2[0,j],h2[0,j]))
print('  if only the count of readouts mattered, slow over fast would be 1. If only the clock mattered, %.2f'%(T['A1']/T['A0']))
print('\nBY NAME, growth per readout x 10,000')
for q in range(6):
    b=stat(full['A0'][q],full['A1'][q]); r=lambda j:'%.2f (%.2f to %.2f)'%(b[j]*1e4,lo[q+1,j]*1e4,hi[q+1,j]*1e4)
    print('  q%-4d fast %-24s slow %-24s | near readout 50: fast %.4f slow %.4f | near 65 microseconds: fast %.4f slow %.4f'%(Q[q],r(4),r(5),b[0],b[1],b[2],b[3]))
print('\nTHE LINK BY PLACE IN THE RUN, all six together, x 10,000')
for c in range(0,63,9): print('  readouts %2d to %2d: fast %5.1f  slow %5.1f'%(c+1,c+9,full['A0'].mean(0)[c:c+9].mean()*1e4,full['A1'].mean(0)[c:c+9].mean()*1e4))
if len(sys.argv)>2:
    g=np.random.default_rng(5); hit=0; n=int(sys.argv[2])
    for t in range(n):
        src={a:g.integers(0,len(P[a]),len(P[a])) for a in P}; d=[]
        for _ in range(200): d.append(stat(link('A0',src['A0'][g.integers(0,len(src['A0']),len(src['A0']))]).mean(0),link('A1',src['A1'][g.integers(0,len(src['A1']),len(src['A1']))]).mean(0))[6])
        a,b=np.percentile(d,[2.5,97.5]); hit+=a<=base[6]<=b
    print('\nthe range for slow over fast held the planted value in %d of %d redrawn runs'%(hit,n))
