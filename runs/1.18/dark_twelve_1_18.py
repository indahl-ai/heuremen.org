# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.18 and the 12 two-patch qubits, 7 October runs with one, two and four pulses (and more) and a matched wait for each, full circle. 2 January 2027, after seeing the data."""
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()): from dark_patch_1_18 import *
import dark_patch_1_18 as Q
def one(c,r):
    q,p,S,E,sep=L.angles(c,r); dn=lambda n:next((x for x in('D0%d'%n,'D%d'%n) if x in S),None); ks=[n for n in(1,2,3,4,6,9) if 'K%d'%n in S and dn(n)]
    def t(n):
        i=q.index(n); z=np.array([S['K%d'%k][i]*np.conj(S[dn(k)][i]) for k in ks]); e=np.array([np.hypot(E['K%d'%k][i]/abs(S['K%d'%k][i]),E[dn(k)][i]/abs(S[dn(k)][i])) for k in ks]); w=1/np.maximum(e,.035)**2; G=np.arange(-1800,1800)/10; s=(w[:,None]*np.cos(np.angle(z)[:,None]-np.radians(np.outer(ks,G)))).sum(0); return float(G[s.argmax()]),float(np.degrees(1/np.sqrt((np.array(ks)**2*w).sum()))),sep[i]
    return q,p,t
print(__doc__)
for c,runs in(('kingston',(1191,1192,1193,1201,1202,1203,1291,1292,1293)),('pittsburgh',(1281,1282,1283))):
    O=[(r,)+one(c,r) for r in runs]; print('\n'+c,'pulsed',sorted(O[0][2])); print('  dark patch, 3 degrees and 3 errors:',[(r,'q%d'%n,round(t(n)[0],1),round(t(n)[1],1),'separation %.1f'%t(n)[2]) for r,q,p,t in O for n in q if n not in p and B[n] and not any(B[m]==B[n] for m in p) and abs(t(n)[0])>=3 and abs(t(n)[0])>3*t(n)[1]])
    for n in[75]+[x for x in range(156) if B[x] is None]:
        r,q,p,t=O[0]
        if n in p: print('  q%d is pulsed'%n); continue
        ab=sorted(nb[n]); lit=[(m,'above' if m<n else 'below',any(B[x]==B[m] for x in p)) for m in ab] if B[n] is None else 'own patch lit: %s'%any(B[x]==B[n] for x in p); print('  q%d %s separation %.1f: %s'%(n,[('%s patch (by q%d) %s'%(s,m,'lit' if l else 'dark')) for m,s,l in lit] if B[n] is None else lit,min(x[3](n)[2] for x in O),['%.1f (%.1f)'%x[3](n)[:2] for x in O]))
