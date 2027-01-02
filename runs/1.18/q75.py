# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Kingston q75, 7 October runs: its own patch dark, yet it turns. Which lit qubit is closest in tone? And does every dark-patch neighbor with a tone that close do the same? 2 January 2027, after seeing the data. Kingston's tones aren't published; fez's are used."""
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()): from dark_twelve_1_18 import *
from tallies_1_18 import tone,home,HOPS
print(__doc__); runs=(1191,1192,1193,1201,1202,1203,1291,1292,1293); O=[(r,)+one('kingston',r) for r in runs]
for r,q,p,t in O: print('run',r,'pulsed set same as the first' if set(p)==set(O[0][2]) else sorted(p),'q75 %.1f (%.1f)'%t(75)[:2])
P=sorted(O[0][2]); print('patch of ten pulsed:',[x for x in P if home(x)==home(75)])
print('closest lit tones to q75:',[('q%d'%m,round(g,1),'MHz',HOPS[75][m],'links') for g,m in sorted((abs(tone('fez',m)-tone('fez',75)),m) for m in P)[:5]])
print('\nevery neighbor with its patch of ten dark, by closest lit tone; nine runs joined by weight')
rows=[]
for n in O[0][1]:
    if n in P or any(home(x)==home(n) for x in P): continue
    v=[x[3](n)[:2] for x in O]; w=np.array([1/e**2 for _,e in v]); a=np.array([t for t,_ in v]); m=(w*a).sum()/w.sum(); rows.append((min((abs(tone('fez',k)-tone('fez',n)),k) for k in P),n,m,1/np.sqrt(w.sum()),a,O[0][3](n)[2]))
for (g,k),n,m,e,a,s in sorted(rows,key=lambda x:x[0]): print('  q%d: closest q%d %.1f MHz, %d links | nine runs joined %.2f (%.2f)%s | same sign in %d of 9 | separation %.1f'%(n,k,g,HOPS[n][k],m,e,'  <-- past 1 and 3 errors' if abs(m)>1 and abs(m)>3*e else '',max((a>0).sum(),(a<0).sum()),s))

print('\nq75, signal under pulses over signal after the equal wait, by number of pulses; and which way the lit-patch neighbors turn in the same run')
for r in runs:
    Q,p,S,E,sep=L.angles('kingston',r); i=Q.index(75); dn=lambda n:next((x for x in('D0%d'%n,'D%d'%n) if x in S),None); ks=[n for n in(1,2,3,4,6,8,9) if 'K%d'%n in S and dn(n)]; t=[x for x in O if x[0]==r][0][3]; lit=[(n,)+t(n)[:2] for n in Q if n not in p and any(home(x)==home(n) for x in p)]; b=[x for x in lit if abs(x[1])>3 and abs(x[1])>3*x[2]]; an=np.degrees(np.angle([S['K%d'%k][i]/S[dn(k)][i] for k in ks]))
    print('  run',r,{k:'%.2f (%.2f)'%(abs(S['K%d'%k][i])/abs(S[dn(k)][i]),np.hypot(E['K%d'%k][i]/abs(S['K%d'%k][i]),E[dn(k)][i]/abs(S[dn(k)][i]))*abs(S['K%d'%k][i])/abs(S[dn(k)][i])) for k in ks},'| angle by count',an.round().astype(int).tolist(),'| lit-patch neighbors past 3: %d negative, %d positive'%(sum(x[1]<0 for x in b),sum(x[1]>0 for x in b)))
