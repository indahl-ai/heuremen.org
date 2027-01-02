# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Every dark reading, near tone or not: was the next qubit along the row (four columns over) pulsed? 2 January 2027, after seeing the data."""
from tallies_1_18 import *
np.set_printoptions(legacy='1.25')
print(__doc__); T=[]
for c,nm,Z,M,S,E,w,Ns in layouts():
    o=signal(Z,M,len(S),lambda m:w(m,8)); a,e=turn(o); (p,n),(d,_)=o['M'],o['D']
    for i,q in enumerate(S):
        if any(home(x)==home(q) for x in E): continue
        st=4 if q%20<16 else 1; C=[x for x in(q-st,q+st) if x in E and x//20==q//20 and (x%20<16)==(q%20<16)]; k=abs(p[i])/max(abs(d[i]),1e-4); ke=np.sqrt(1+k*k)/max(abs(d[i]),1e-4)/np.sqrt(n)
        T.append(dict(c=c,lay=nm,q=q,C=C,g=min([abs(tone(c,x)-tone(c,q)) for x in C] or [999]),up=abs(a[i]/8)>1 and abs(a[i])>3*e[i],lost=1-k>3*ke,turn=-a[i]/8,kept=k))
f=lambda V:'%d readings, turned %d, lost signal %d'%(len(V),sum(x['up'] for x in V),sum(x['lost'] for x in V))
print('next along the row pulsed:',f([x for x in T if x['C']]),'| not pulsed:',f([x for x in T if not x['C']]))
for lo,hi in((0,5),(5,10),(10,20),(20,900)): print('  gap %d to %d MHz:'%(lo,hi),f([x for x in T if x['C'] and lo<=x['g']<hi]),'| fez and marrakesh only:',f([x for x in T if x['C'] and lo<=x['g']<hi and x['c']!='kingston']))
print('turned, next along the row not pulsed:',[(x['c'],x['lay'],'q%d'%x['q'],round(x['turn'],1),round(x['kept'],2)) for x in T if x['up'] and not x['C']])
print('turned or lost with it pulsed and over 5 MHz away:',[(x['c'],x['lay'],'q%d by %s'%(x['q'],x['C']),round(x['g'],1),round(x['turn'],1),round(x['kept'],2)) for x in T if (x['up'] or x['lost']) and x['C'] and x['g']>=5])
