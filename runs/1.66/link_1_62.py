# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,re,sys,collections,numpy as np
R=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/'); RUNS={'kingston':(1191,1192,1193,1201,1202,1203),'pittsburgh':(1281,1282,1283)}
P=json.load(open(os.path.expanduser('~/repo/arxiv_one_readout/control_run/backend_properties_ibm_kingston.json'))); NB=collections.defaultdict(set)
for g in P['gates']:
    if len(g['qubits'])==2: a,b=g['qubits']; NB[a].add(b); NB[b].add(a)
G=np.arange(-1800,1800)/10
def load(c,r):
    z=np.load(R+'ibm_%s/run%d_results.npz'%(c,r)); m=json.load(open(R+'ibm_%s/run%d_meta.json'%(c,r))); L={}
    for f in z.files: a,l=f.rsplit('__L',1); L[a]=max(L.get(a,0),int(l))
    return z,L,[int(x) for x in m['all_q']]
def angles(c,r,shift=0.):
    ""
    z,L,q=load(c,r); f0,f1=(z['%s__L%d'%(f,L[f])] for f in('F0','F1')); mid=(f0.mean(0)+f1.mean(0))/2; half=(f1.mean(0)-f0.mean(0))/2; rd=lambda a:((a-mid)*half.conj()).real/abs(half)**2+shift
    first=z['K1|X__L1']; pulsed={q[i] for i in range(len(q)) if np.isfinite(first[:,i]).all() and abs(first[:,i]).sum()>0}
    S={}; E={}
    for a in {k.split('|')[0] for k in L if '|' in k}:
        x,y=(rd(z['%s|%s__L%d'%(a,h,L[a+'|'+h])]) for h in 'XY'); S[a]=x.mean(0)+1j*y.mean(0); E[a]=np.sqrt((x.var(0)+y.var(0))/2/len(x))
    sep=2/np.sqrt((rd(f0).var(0)+rd(f1).var(0))/2); return q,pulsed,S,E,sep
def fit(S,E,i,up,down,ks):
    k=np.array(ks); u=np.array([S[up+str(n)][i] for n in ks]); d=np.array([S[down+str(n)][i] for n in ks]); e=np.array([np.hypot(E[up+str(n)][i]/abs(S[up+str(n)][i]),E[down+str(n)][i]/abs(S[down+str(n)][i])) for n in ks]); p=np.angle(u*d.conj())
    best=lambda w:(lambda s:(G[np.argmax(s)],np.max(s)/w.sum(),s))(abs((w[:,None]*np.exp(1j*(p[:,None]-np.radians(k[:,None]*G[None])))).sum(0)))
    g,good,s=best(1/np.maximum(e,.05)**2); far=abs((G-g+180)%360-180)>20; km=(k-k.mean()); return g,good,s[far].max()/s.max(),np.degrees(1/np.sqrt((km**2/np.maximum(e,.05)**2).sum())),np.degrees(p)
if __name__=='__main__':
    for c,rs in RUNS.items():
        A=[angles(c,r) for r in rs]; pulsed=set().union(*[a[1] for a in A]); q=A[0][0]; ks=[[n for n in(1,2,3,4,6,9) if {'D0%d'%n,'D1%d'%n,'K%d'%n,'S1%d'%n}<=set(a[2])] for a in A]
        names=[n for n in q if n not in pulsed and NB[n]&pulsed]; rows=[]; print('\n%s: %d wired neighbors, counts of pulses %s'%(c,len(names),ks))
        for n in names:
            i=q.index(n); D=[fit(a[2],a[3],i,'D1','D0',k) for a,k in zip(A,ks)]; I=[fit(a[2],a[3],i,'S1','K',k) for a,k in zip(A,ks)]; cm=lambda v:float(np.degrees(np.angle(np.exp(1j*np.radians(v)).sum()))); d,l=cm([x[0] for x in D]),cm([x[0] for x in I]); w=lambda x:(x+180)%360-180; df=[w(y[0]-x[0]) for x,y in zip(D,I)]; sep=min(a[4][i] for a in A); rows.append((n,d,l,cm(df),np.std([w(v-cm(df)) for v in df],ddof=1)/np.sqrt(len(df)),sep,min(min(x[1] for x in D),min(x[1] for x in I)),max(max(x[2] for x in D),max(x[2] for x in I)),D,I,sorted(NB[n]&pulsed)))
        for n,d,l,x,e,sep,good,alt,D,I,w in rows:
            if abs(d)>15 or abs(l)>15 or sep<3 or abs(x)>max(1,3*e): print('  q%d wired to %s, separation %.1f: dark %.1f, lit %.1f, change %.1f (%.1f) | dark runs %s lit runs %s | worst line %.2f, next best rate %.2f as good'%(n,w,sep,d,l,x,e,[round(float(v[0]),1) for v in D],[round(float(v[0]),1) for v in I],good,alt))
        big=[r for r in rows if r[5]>=3 and abs(r[1])>1 and abs(r[1])>4*np.std([v[0] for v in r[8]],ddof=1)/np.sqrt(len(rs))]; a=np.array([(r[1],r[2]) for r in big]); print('  readable and drifting over 1: %d, lit over dark %.3f: %s'%(len(big),(a[:,0]*a[:,1]).sum()/(a[:,0]**2).sum(),', '.join('q%d %.1f to %.1f'%(r[0],r[1],r[2]) for r in big)))
        for n in (131,) if c=='kingston' else (57,):
            i=q.index(n); print('  q%d angles by count, dark then lit:'%n)
            for r,a,k in zip(rs,A,ks): print('    run',r,k,fit(a[2],a[3],i,'D1','D0',k)[4].round().tolist(),fit(a[2],a[3],i,'S1','K',k)[4].round().tolist(),'signal dark 0/1 and lit 0/1',[round(float(min(abs(a[2][m+str(x)][i]) for x in k)),2) for m in('D0','D1','K','S1')],'error',round(float(a[3]['K1'][i]),2))
            for sh in (-.2,-.1,.1,.2): B=[angles(c,r,sh) for r in rs]; print('    zero point moved %+.1f: dark %s lit %s'%(sh,[round(float(fit(a[2],a[3],i,'D1','D0',k)[0]),1) for a,k in zip(B,ks)],[round(float(fit(a[2],a[3],i,'S1','K',k)[0]),1) for a,k in zip(B,ks)]))
