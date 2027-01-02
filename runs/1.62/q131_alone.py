# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from link_1_62 import *
c='kingston'; W=lambda x:(x+180)%360-180
for rs,t in(((1191,1192,1193,1201,1202,1203),'BOTH LIT'),((1051,1052,1053,1071,1072,1073,1171,1172,1173),'Q130 LIT, Q132 NOT')):
    print('\n'+t)
    for r in rs:
        q,pulsed,S,E,sep=angles(c,r); i=q.index(131); ks=[n for n in(1,2,3,4,6,8,9,12,16,24,32) if {'K%d'%n,'S1%d'%n}<=set(S)]
        for K in(ks,[k for k in ks if k<=4]):
            g,good,alt,err,p=fit(S,E,i,'S1','K',K); print('  run %d pulsed q130 %s q132 %s sep %.1f counts %s: 1 less 0 %.1f a pulse, line %.2f, next best %.2f as good, error %.1f | angles %s | signal K %s S1 %s, error %.2f'%(r,130 in pulsed,132 in pulsed,sep[i],K,g,good,alt,err,p.round().tolist(),[round(float(abs(S['K%d'%n][i])),2) for n in K],[round(float(abs(S['S1%d'%n][i])),2) for n in K],E['K1'][i]))

print('\nHOW FAR THE SAME NEIGHBORS AGREE between the two layouts (wired to the same pulsed qubits in both): 1 less 0, a pulse')
A=[angles(c,r) for r in(1191,1192,1193)]; B=[angles(c,r) for r in(1051,1052,1053)]; q=A[0][0]; pa=set().union(*[a[1] for a in A]); pb=set().union(*[a[1] for a in B]); ks=[1,2,3,4,6]
for n in q:
    if n in pa or n in pb or not(NB[n]&pa) or not(NB[n]&pb): continue
    i=q.index(n); cm=lambda v:np.degrees(np.angle(np.exp(1j*np.radians(v)).sum())); a=cm([fit(x[2],x[3],i,'S1','K',ks)[0] for x in A]); b=cm([fit(x[2],x[3],i,'S1','K',ks)[0] for x in B])
    if max(abs(a),abs(b))>2: print('  q%d wired to lit %s in the first, %s in the second: %.1f, %.1f'%(n,sorted(NB[n]&pa),sorted(NB[n]&pb),a,b))
