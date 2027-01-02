# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Two candidates for one neighbor's turn: the pulsed qubit in its own patch, or a pulsed qubit in another patch with nearly the same readout tone. These are the runs where the second was pulsed and the first was not. 2 January 2027, defined after seeing the data.
Which qubits were pulsed is read from the raw registers. Turn in degrees a pulse through 1, 2, 3 and 4 pulses against the same run's idle waits, filled two ways: a straight line between the waits of 0 and 10 us, and a curve through 0, 10, 20 and 30 us. Usual direction positive.
python3 which_light.py which_light_arms.txt tones.json counts from the posted table: one row a run, arm and way of finding 0 and 1, with the signal as two numbers and its error. Add the raw folder as a third argument to make that table from the raw runs, which are too large to post. Error: one standard error from the shots. Needs numpy.
Left out because they test nothing: fez runs 1081 to 1083, where q22 was pulsed and q11 was not. q30 sat at 0 there and was never put halfway, so it had no turn to show. A qubit at 0 reads a signal of 1.41 here, and the script stops on anything over 1.2."""
import sys,re,json,glob,numpy as np
np.set_printoptions(legacy='1.25',suppress=True); print(__doc__)
T=json.load(open(sys.argv[2])); LEN=dict(fez=1.66,marrakesh=2.684,kingston=2.18)
pat=lambda q:(q%20//4,q//40) if q%20<16 else ((q%20-16,q//40) if q%40<20 else ('between patches',q))
JOBS=[('marrakesh',28,11,32,(911,912,913)),('marrakesh',34,33,70,(996,)),('fez',19,33,59,(411,412,413,421,422,423,671,901,902,903)),('marrakesh',19,33,59,(311,312,313,321,322,323,621,622,623,681,691,692,693)),('kingston',19,33,59,(331,332,333,341,342,343,661,761,762,763))]
def arms(f,q,own_points):
    z=np.load(f); F=set(z.files); c0=z['F0__L1'].mean(0)[q]; d=z['F1__L1'].mean(0)[q]-c0; last={}
    for k in F:
        if k[:1] in 'TK' and '|' in k: a,n=k.split('__L'); last[a]=max(last.get(a,0),int(n))
    if own_points:
        s=np.concatenate([z['%s__L%d'%(a,last[a])][:,q] for a in sorted(last)]); A,B=c0,c0+d
        for _ in range(60): w=abs(s-A)<abs(s-B); A,B=s[w].mean(),s[~w].mean()
        c0,d=A,B-A
    o=[]
    for a in ('T0','T10','T20','T30','K1','K2','K3','K4'):
        v=[]
        for s in 'XY': p=2*np.real((z['%s|%s__L%d'%(a,s,last[a+'|'+s])][:,q]-c0)*np.conj(d))/abs(d)**2-1; v+=[p.mean(),p.std()/len(p)**.5]
        o.append((a,v[0],-v[2],np.hypot(v[1],v[3])/2**.5))
    return o,sorted(int(i) for i in np.where(abs(z['K2|X__L1']).sum(0)>0)[0])
if len(sys.argv)>3:
    o=['processor neighbor run own_shots pulsed_qubits arm re im error']
    for c,q,own,oth,runs in JOBS:
        for r in runs:
            for op in (0,1):
                A,lit=arms(sys.argv[3].rstrip('/')+'/ibm_%s/run%d_results.npz'%(c,r),q,op); o+=['%s %d %d %d %s %s %.5f %.5f %.5f'%(c,q,r,op,','.join(map(str,lit)),a,x,y,e) for a,x,y,e in A]
    open(sys.argv[1],'w').write('\n'.join(o)+'\n'); sys.exit('table written, %d rows'%(len(o)-1))
Z={}
for l in open(sys.argv[1]).read().split('\n')[1:]:
    if l: c,q,r,op,lit,a,x,y,e=l.split(); Z.setdefault((c,int(q),int(r),int(op)),({},[int(m) for m in lit.split(',')]))[0][a]=(float(x)+1j*float(y),float(e))
def one(c,r,q,own_points):
    A,lit=Z[c,q,r,int(own_points)]; h=lambda a:(A[a][0],A[a][1]/max(abs(A[a][0]),1e-9))
    W=[0,10,20,30]; I=[h('T%d'%w) for w in W]; ph=np.unwrap([np.angle(a[0]) for a in I]); co=np.polyfit(W,ph,2); out=[]
    for fill in ('line','curve'):
        n=s=0; pr=None
        for k in (1,2,3,4):
            t=k*LEN[c]; base=ph[0]+(ph[1]-ph[0])*t/10 if fill=='line' else np.polyval(co,t); m,e=h('K%d'%k); a=-np.degrees(np.angle(m*np.exp(-1j*base))); a=a if pr is None else a+360*np.round((pr*k-a)/360); pr=a/k; w=1/np.degrees(np.hypot(e,I[0][1]))**2; n+=w*k*a; s+=w*k*k
        out.append(n/s)
    return lit,out[0],out[1],s**-.5,abs(I[1][0]),-np.degrees(ph[1]-ph[0])/10
for own_points in (False,True):
  print('\n\n=== 0 AND 1 TAKEN FROM '+("THE QUBIT'S OWN SHOTS" if own_points else 'THE CALIBRATION ARMS')+' ===')
  for c,q,own,oth,runs in JOBS:
      t={int(k):1000*v for k,v in T['fez' if c=='kingston' else c].items()}; V=[]; print('\n%s q%d: q%d pulsed (%.0f MHz away), q%d never pulsed (%.0f MHz)'%(c,q,oth,abs(t[q]-t[oth]),own,abs(t[q]-t[own])))
      for r in runs:
          lit,a,b,e,s,w=one(c,r,q,own_points); assert oth in lit and own not in lit
          V.append((a,b,e)); print('   run %-5d turn %6.2f by the line, %6.2f by the curve, error %.2f | signal after 10 us idle %.2f, idle drift %.1f deg/us | also pulsed in its patch: %s | %d pulsed in all'%(r,a,b,e,s,w,[m for m in lit if pat(m)==pat(q)],len(lit)))
      assert s<1.2
      V=np.array(V); g=1/V[:,2]**2
      for i,n in ((0,'line'),(1,'curve')): m=(V[:,i]*g).sum()/g.sum(); print('   all runs, %s: %.2f, error from the shots %.2f, from the spread between runs %s'%(n,m,g.sum()**-.5,'%.2f'%(V[:,i].std(ddof=1)/len(V)**.5) if len(V)>1 else 'one run'),'| middle run %.2f'%np.median(V[:,i]))
