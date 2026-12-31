# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os
import numpy as np
D=os.path.expanduser('~/repo/experts/rigetti/grow32/tone8/'); z=np.load(D+'tone8.npz'); M=json.load(open(D+'meta.json'))['measured_qubits']; med=np.median; g=np.random.default_rng(42)
LIT=[7, 22, 27, 57, 62, 72, 104]
FAR=[1, 2, 42, 78, 88, 92, 98, 100]
S=[q for q in M if q not in LIT and q not in FAR]; ix=[M.index(q) for q in S]
def arrow(arm,n):
    X,Y=[1-2.*z[json.dumps(['tone',arm,n,h])][:,ix] for h in 'XY']; return X.mean(0)+1j*Y.mean(0),len(X)
rng=lambda f,n:tuple(np.percentile([f(g.integers(0,n,n)) for _ in range(4000)],[2.5,97.5])); al=np.arange(len(S)); print(len(S),'neighbors, every one in')
for n in (4,6,8):
    (a,m),(b,k)=arrow('ON',n),arrow('OFF',n); pa,pb=abs(a)**2-(2-abs(a)**2)/m,abs(b)**2-(2-abs(b)**2)/k; own=abs(a)/abs(b); G=lambda i:np.sqrt(max(pa[i].mean(),1e-9)/pb[i].mean()); H=lambda i:med(own[i]); R=lambda i:np.sqrt(max(med(pa[i]),1e-9)/med(pb[i]))
    print('%d pulses: taken together %.3f (%.3f to %.3f) | the middle neighbor, each against its own pulse-off reading, %.3f (%.3f to %.3f), kept less on %d of %d | middle signal on over middle signal off, two different neighbors, %.3f (%.3f to %.3f)'%((n,G(al))+rng(G,len(S))+(H(al),)+rng(H,len(S))+((own<1).sum(),len(S),R(al))+rng(R,len(S))))
    o=np.argsort(pa-pb); print('   lost most, off to on: '+', '.join('q%d %.2f to %.2f'%(S[i],abs(b[i]),abs(a[i])) for i in o[:5])+' | gained most: '+', '.join('q%d %.2f to %.2f'%(S[i],abs(b[i]),abs(a[i])) for i in o[::-1][:4]))
