# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.61, second reading, 2 January 2027, after seeing the data. Reads shares_rows.json and nothing else.
The share is how much of a neighbor's turn depends on the pulsed qubit reading 1: 100 in 100 if the turn needs it, 0 if it does not.
The first count followed the angle from one pulse count to the next. A qubit that goes round more than half a circle between 6 and 9 pulses loses a circle that way. Here all pulse counts are fitted at once.
The waits are 10 microseconds apart, so a turn can also be a whole number of circles out. Every share is printed with the turn as it falls and with the circle that gives the smallest turn.
use: python3 shares.py"""
import json,os,collections,numpy as np
D=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'shares_rows.json')))['rows']; US=dict(fez=1.664,kingston=2.179,pittsburgh=2.179,marrakesh=2.684)
small=lambda t,c:min((((t+m*36*US[c]+180)%360)-180 for m in range(-3,4)),key=abs)
def share(rows,turn,cut=None,out=(),top=5):
    N={}; left=[]
    for c,run,q,w,T0,T1,T2,g,v,raw in rows:
        T={'first':T0,'falls':T1,'smallest':small(T1,c),'curve':T2,'curve, smallest':small(T2,c)}[turn]
        if q in out: continue
        if cut and abs(T)>=cut: left.append(q); continue
        x=N.setdefault(q,[0,0,[]]); x[0]+=g*T/v; x[1]+=T*T/v; x[2].append(T)
    Q=sorted(N,key=lambda q:-N[q][1]); a=np.array([N[q][0] for q in Q]); b=np.array([N[q][1] for q in Q]); i=np.random.default_rng(1).integers(0,len(Q),(4000,len(Q))); r=100*np.percentile(a[i].sum(1)/b[i].sum(1),[2.5,97.5])
    s='%d neighbors, share %.0f (%.0f to %.0f)'%(len(Q),100*a.sum()/b.sum(),*r)
    if len(Q)>12: s+=', without the ten that turn most %.0f (error %.0f)'%(100*a[10:].sum()/b[10:].sum(),100/np.sqrt(b[10:].sum()))
    s+=' | carried by '+', '.join('q%d %.0f%% (own share %.0f, turns %.1f to %.1f)'%(q,100*N[q][1]/b.sum(),100*N[q][0]/N[q][1],min(N[q][2]),max(N[q][2])) for q in Q[:top])
    return s+(' | left out %d readings: %s'%(len(left),', '.join('q%d'%q for q in sorted(set(left)))) if left else '')
if __name__=='__main__':
    print(__doc__)
    for c in US:
        R=[r for r in D if r[0]==c]; two=[r for r in R if not r[3]]; print('\n'+c.upper())
        print(' two links away, no wire to a pulsed qubit')
        for t in('smallest','falls','curve, smallest','curve'): print('  every reading in, %s: %s'%(t,share(two,t)))
        print('  under 20 degrees only, smallest: '+share(two,'smallest',20)); print('  under 20 degrees only, as first counted: '+share(two,'first',20))
        if c=='pittsburgh': print('  without q58, every reading in, smallest: '+share(two,'smallest',out=(58,)))
        if c=='marrakesh': print('  without q62, every reading in, falls: '+share(two,'falls',out=(62,))); print('  without q91, every reading in, smallest: '+share(two,'smallest',out=(91,))); print('  without q91, every reading in, falls: '+share(two,'falls',out=(91,))); print('  q62 alone, falls: '+share([r for r in two if r[2]==62],'falls'))
        if c=='kingston': print('  without q81, every reading in, smallest: '+share(two,'smallest',out=(81,))); print('  without q81, every reading in, falls: '+share(two,'falls',out=(81,)))
        if c=='fez': print('  without q57, every reading in, falls: '+share(two,'falls',out=(57,)))
        print(' one link or two'); print('  every reading in, smallest: '+share(R,'smallest')); print('  every reading in, falls: '+share(R,'falls')); print('  under 20 degrees only, as first counted: '+share(R,'first',20))
    print('\nTHE NAMED ONES, two links: run, turn as first counted, all rows at once, smallest circle, turn added per pulse in 1 (error)')
    for c,Q in(('fez',(78,54,62,57)),('kingston',(65,147,17,18,81)),('pittsburgh',(58,106,118)),('marrakesh',(61,153,21,128,62,91))):
        for q in Q: print(' ',c,'q%d'%q,' | '.join('%d: %.1f, %.1f, %.1f, %+.1f (%.1f)'%(r[1],r[4],r[5],small(r[5],c),r[7],r[8]**.5) for r in D if r[0]==c and r[2]==q and not r[3]))
    print('\nTHE SAME MARRAKESH QUBITS IN LAYOUTS WHERE THEY ARE WIRED TO A PULSED QUBIT: run, all rows at once as it falls, smallest circle')
    for q in(61,153,21): print('  q%d'%q,' | '.join('%d: %.1f, %.1f'%(r[1],r[5],small(r[5],'marrakesh')) for r in D if r[0]=='marrakesh' and r[2]==q and r[3]))
    print('\nMARRAKESH q61, angle after 1, 2, 3, 4, 6 and 9 pulses'); [print('  run',r[1],r[9]) for r in D if r[0]=='marrakesh' and r[2]==61 and not r[3]]
