# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from link_1_62 import *
w=lambda x:(x+180)%360-180
def rate(S,E,i,a,b,ks,c=None,d=None):
    z=[];e=[]
    for n in ks:
        v=S[a+str(n)][i]*np.conj(S[b+str(n)][i]); s=(E[a+str(n)][i]/abs(S[a+str(n)][i]))**2+(E[b+str(n)][i]/abs(S[b+str(n)][i]))**2
        if c: v=v*np.conj(S[c+str(n)][i])*S[d+str(n)][i]; s+=(E[c+str(n)][i]/abs(S[c+str(n)][i]))**2+(E[d+str(n)][i]/abs(S[d+str(n)][i]))**2
        z.append(np.angle(v)); e.append(np.sqrt(s))
    k=np.array(ks); q=1/np.maximum(e,.035)**2; s=(q[:,None]*np.cos(np.array(z)[:,None]-np.radians(k[:,None]*G[None]))).sum(0)/q.sum(); return G[s.argmax()],s.max()
for c,rs in RUNS.items():
    A=[angles(c,r) for r in rs]; pulsed=set().union(*[a[1] for a in A]); q=[n for n in A[0][0] if n not in pulsed]; T=[];C=[];F=[];FC=[]
    for a in A:
        ks=[n for n in(1,2,3,4,6) if 'S1%d'%n in a[2] and 'K%d'%n in a[2] and 'D0%d'%n in a[2] and 'D1%d'%n in a[2]]; ix=a[0].index; t=[rate(a[2],a[3],ix(n),'K','D0',ks) for n in q]; x=[rate(a[2],a[3],ix(n),'S1','D1',ks,'K','D0') for n in q]; T.append([v[0] for v in t]);F.append([v[1] for v in t]);C.append([v[0] for v in x]);FC.append([v[1] for v in x])
    T,C,F,FC=map(np.array,(T,C,F,FC)); cm=lambda M:np.degrees(np.angle(np.exp(1j*np.radians(M)).mean(0))); t,x=cm(T),cm(C); se=np.sqrt((w(C-x)**2).sum(0)/(len(rs)-1)/len(rs)); sep=np.array([min(a[4][a[0].index(n)] for a in A) for n in q]); n=len(q)
    f=lambda I,o:(t[o][I]*x[o][I]).sum(-1)/(t[o][I]**2).sum(-1); print('\n%s, %d neighbors, %d readable'%(c,n,(sep>=3).sum()))
    for lab,o in(('readable',sep>=3),('readable, q57 aside',(sep>=3)&(np.array(q)!=57)),('all',sep>-1),('all but q131',np.array(q)!=131),('all but q131 and q146',~np.isin(q,[131,146])),('all but q146',np.array(q)!=146)):
        N=o.sum(); print('  %s, %d: start changes %.1f%% of the turn, %s'%(lab,N,100*f(np.arange(N),o),['%.0f to %.0f'%tuple(100*np.percentile(f(np.random.default_rng(s).integers(0,N,(4000,N)),o),[2.5,97.5])) for s in(1,2)]))
    for i in np.argsort(-abs(t)):
        if abs(t[i])>10 or abs(x[i])>max(2,4*se[i]) or sep[i]<3: print('   q%d sep %.1f: turn %.1f runs %s fit %.2f | change %.1f (%.1f) runs %s fit %.2f'%(q[i],sep[i],t[i],T[:,i].round(1).tolist(),F[:,i].min(),x[i],se[i],C[:,i].round(1).tolist(),FC[:,i].min()))
