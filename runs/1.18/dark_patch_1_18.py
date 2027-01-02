# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.18, by name: could a neighbor in a dark patch be turning a whole circle and reading as still? 2 January 2027, after seeing the data.
All 1,221 dark readings come from eight pulses, where 45 degrees a pulse reads as none.
A. Each neighbor's known turn, 39 pulsed, on the full circle. If it turned that much in the dark too, its eight-pulse reading would be a number we can work out. Which dark readings fit that?
B. Kingston and pittsburgh runs of 7 October with one, two and four pulses (and more) and a wait for each. One pulse sees up to half a circle. Every dark-patch neighbor, by name."""
from allcounts import *
import collections,re
import link_1_62 as L
print(__doc__); nb=collections.defaultdict(set)
for c in('fez','kingston','marrakesh'):
    for a,b in json.load(open(A+'reach_run/job_reach_ibm_%s.json'%c))['info']['coupling_edges']: nb[a].add(b); nb[b].add(a)
xy=lambda q:(q%20,2*(q//20)) if q%20<16 else ((3 if (q//20)%2==0 else 1)+4*(q%20-16),2*(q//20)+1)
B={q:(xy(q)[0]//4,(q//20)//2) for q in range(156) if q%20<16}
for q in range(156):
    if q%20>=16: s={B[m] for m in nb[q]}; B[q]=s.pop() if len(s)==1 else None
tot=0; fits=[]; near=0; faint=0
for c in('fez','kingston','marrakesh'):
    S,H=control(c); D={n:angle(H,n) for n in(2,4,8)}; k,_,er,_=fit(D); K=dict(zip(S,zip(k,er))); J=json.load(open(A+'control_run/job_ibm_%s.json'%c)); Z=np.load(A+'control_run/raw_ibm_%s.npz'%c); E=[]
    for kk,El in((10,J['K10']),(1,J['K1'])): h=arms(J,Z,len(S),lambda m:(m['mode'],m['N'],m['setting'][0]) if m['arm']=='C' and m['K']==kk else None); a,e=angle(h,8); E+=[('%d pulsed'%kk,q,a[i],e[i]) for i,q in enumerate(S) if B[q] and not any(B[m]==B[q] for m in El)]
    J=json.load(open(A+'reach_run/job_reach_ibm_%s.json'%c)); Z=np.load(A+'reach_run/raw_reach_ibm_%s.npz'%c)
    for l,Y in enumerate(J['info']['layouts']): h=arms(J,Z,len(Y['S']),lambda m:(m['mode'],m['N'],m['setting'][0]) if m['layout']==l else None); a,e=angle(h,8); E+=[('layout %d'%l,q,a[i],e[i]) for i,q in enumerate(Y['S']) if B[q] and not any(B[m]==B[q] for m in Y['E'])]
    tot+=len(E); big=[x for x in E if x[1] in K and abs(K[x[1]][0])>=3 and abs(K[x[1]][0])>3*K[x[1]][1]]; u=[x for x in E if x[1] not in K]; f=[x for x in big if abs(wrap(8*K[x[1]][0]-x[2]))<3*np.hypot(x[3],8*K[x[1]][1])]; print('%s: %d dark readings, %d on neighbors that turn 3 or more with 39 pulsed, %d on qubits not read as neighbors there'%(c,len(E),len(big),len(u)))
    for g,nm in(([x for x in f if abs(K[x[1]][0])>22.5],'past 22.5'),([x for x in f if abs(K[x[1]][0])<=22.5],'under 22.5')): print('   dark reading fits the full known turn, %s: %s'%(nm,['%s q%d known %.1f would read %.1f, reads %.1f (%.1f)'%(x[0],x[1],K[x[1]][0],wrap(8*K[x[1]][0])/8,x[2]/8,x[3]/8) for x in g]))
print('dark readings in all: %d'%tot)
print('\nB. 7 October runs')
W=lambda v:(v+180)%360-180; who=collections.defaultdict(list)
for c,runs in(('kingston',(1191,1192,1193,1201,1202,1203,1291,1292,1293)),('pittsburgh',(1281,1282,1283))):
    R=[]
    for r in runs:
        try: q,p,S,E,sep=L.angles(c,r)
        except Exception as ex: print('  run',r,'not read:',repr(ex)[:90]); continue
        dn=lambda n:next((x for x in('D0%d'%n,'D%d'%n) if x in S),None); ks=[n for n in(1,2,3,4,6,9) if 'K%d'%n in S and dn(n)]
        if 1 not in ks: print('  run',r,'no one-pulse arm with a wait:',sorted(S)[:12]); continue
        lit={B[m] for m in p}|set()
        for i,n in enumerate(q):
            if n in p or not B[n]: continue
            z=np.array([S['K%d'%k][i]*np.conj(S[dn(k)][i]) for k in ks]); e=np.array([np.hypot(E['K%d'%k][i]/abs(S['K%d'%k][i]),E[dn(k)][i]/abs(S[dn(k)][i])) for k in ks]); w=1/np.maximum(e,.035)**2; G=np.arange(-1800,1800)/10; s=(w[:,None]*np.cos(np.angle(z)[:,None]-np.radians(np.outer(ks,G)))).sum(0); R.append((r,n,B[n] in lit,float(G[s.argmax()]),float(np.degrees(1/np.sqrt((np.array(ks)**2*w).sum()))),float(np.degrees(np.angle(z[0]))),float(np.degrees(e[0])),sep[i]))
    for lit in(True,False):
        X=[x for x in R if x[2]==lit]; ld=[x for x in X if abs(x[3])>=3 and abs(x[3])>3*x[4]]; one=[x for x in X if x[6]<12]; print('%s, patch %s: %d readings on %d neighbors in %d runs | turned 3 or more: %d | largest single-pulse angle among the %d clear ones: %.0f'%(c,'lit' if lit else 'dark',len(X),len({x[1] for x in X}),len({x[0] for x in X}),len(ld),len(one),max([abs(x[5]) for x in one] or [0])))
        if not lit:
            by=collections.defaultdict(list); [by[x[1]].append(x) for x in X]
            for n in sorted(by): print('   q%d, separation %.1f: turn a pulse %s | one pulse alone %s'%(n,min(x[7] for x in by[n]),['%.1f (%.1f)'%(x[3],x[4]) for x in by[n]],['%.0f (%.0f)'%(x[5],x[6]) for x in by[n]]))
