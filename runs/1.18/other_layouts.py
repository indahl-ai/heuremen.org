# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Our other October layouts on six processors: does a neighbor turn when its own patch is dark? 2 January 2027, defined after seeing the data.
angles.tsv has where each neighbor's arrow points (x, y, averaged over the shots) in every run: after plain waits of 0, 10, 20, 30 and 60 microseconds, after 1 to 9 readout pulses on the qubits named in layouts.tsv, and in some runs after dark waits exactly as long as those pulses. Phoenix is not in it, because it is wired differently.
A turn is how far the arrow with the pulses lags the arrow in the dark, in degrees a pulse, from all the pulse rows at once.
PART 1 uses only the runs that have dark waits as long as the pulses. Each pulse row is read against its own dark wait, so there is nothing to choose.
PART 2 uses every run. The dark arrow is drawn through the plain waits, 10 microseconds apart. A neighbor that goes round a whole circle between two waits is read one circle out, which moves the turn by 36 times the pulse length in microseconds. We allow up to three lost circles either way and take the smallest turn, lit or dark alike. We chose three after seeing that two were not enough. It folds a large turn to a smaller one, and it brings a random angle under 3 degrees 10 to 12 times in 100.
Two ways to draw the wait: a cubic through 0 to 30, and a bend through 0 to 60, or to 30 in the few runs that stop there. Patches are ten qubits, nine in the bottom four; the older count, with patches of eight and the 12 qubits below them left out, is beside it.
python3 other_layouts.py other_layouts.zip   Needs numpy."""
import sys,io,zipfile,collections,numpy as np
print(__doc__); Z=zipfile.ZipFile(sys.argv[1]); tab=lambda f:[l.split('\t') for l in Z.read('other_layouts/'+f).decode().split('\n')[1:] if l]
LAY={(a,int(b)):(float(us),int(n),[int(x) for x in p.split()]) for a,b,us,n,p in tab('layouts.tsv')}; ROW=collections.defaultdict(dict); SEP={}
for c,l,r,q,s,k,x,y in tab('angles.tsv'): ROW[c,int(l),int(q),int(r)][k]=float(x)-1j*float(y)
RUNS={k[:2]+(k[3],) for k in ROW}; OWN={k[:2]+(k[3],) for k,v in ROW.items() if 'dark as long as 1' in v}; print('%d runs of %d layouts, %d of the runs with dark waits as long as the pulses'%(len(RUNS),len(LAY),len(OWN)))
T12={q for q in range(156) if q%40>=36}; up=lambda q:((q%20//4 if q%20<16 else q%20-16),q//40); TRY=np.arange(-180,180,.1); wrap=lambda a:(a+180)%360-180
def fit(a,k):
    ""
    a=a/max(abs(a).max(),1e-9); t=TRY[(a[:,None]*np.exp(1j*np.radians(k[:,None]*TRY))).real.sum(0).argmax()]; d=np.degrees(np.angle(a*np.exp(1j*np.radians(k*t)))); w=abs(a)**2; return t,np.sqrt((w*d**2).sum()/max(len(k)-1,1)/(w*k*k).sum())
def read(v,us,way):
    k=np.array(sorted(int(n.split()[1]) for n in v if n.startswith('pulses')),float); h=np.array([v['pulses %d'%i] for i in k])
    if way=='own dark waits':
        k=np.array([i for i in k if 'dark as long as %d'%i in v]);
        if len(k)<3: return None
        h=np.array([v['pulses %d'%i] for i in k]); d=np.array([v['dark as long as %d'%i] for i in k]); return fit(h*np.conj(d)/np.maximum(abs(d),1e-9),k)
    t=np.array([i for i in (0,10,20,30,60.) if 'wait %d'%i in v]); p=np.unwrap([np.angle(v['wait %d'%i]/v['wait 0']) for i in t])
    if way=='cubic': f=np.polyfit(t[:4],p[:4],3); m=k*us<=30
    elif len(t)<5: f=np.polyfit(t,p,2); m=k*us<=30
    else: p[4]+=2*np.pi*round((np.polyval(np.polyfit(t[1:4],p[1:4],1),60)-p[4])/2/np.pi); f=np.polyfit(t,p,2); m=k*us<=60
    k,h=k[m],h[m]; a,e=fit(h/v['wait 0']*np.exp(-1j*np.polyval(f,k*us)),k); return min((wrap(a+n*36*us) for n in range(-3,4)),key=abs),e
def table(way):
    o=collections.defaultdict(list)
    for (c,l,q,r),v in ROW.items():
        x=read(v,LAY[c,l][0],way)
        if x: o[c,l,q].append(x+(max(abs(v[n]) for n in v if n.startswith('pulses') and int(n.split()[1])==max(int(m.split()[1]) for m in v if m.startswith('pulses'))),))
    return o
def every(v,g=3): return min(abs(x[0]) for x in v)>=g and abs(sum(np.sign(x[0]) for x in v))==len(v)
def past(v): return every(v,1) and all(abs(x[0])>3*x[1] for x in v)
def count(o,ten):
    a=collections.defaultdict(list)
    for (c,l,q),v in o.items():
        if not ten and q in T12: continue
        a[any(up(m)==up(q) and (ten or m not in T12) for m in LAY[c,l][2]),len(v)>1].append(((c,l,q),v))
    return a
TAB={w:table(w) for w in('own dark waits','cubic','bend')}; NOTE={'own dark waits':'PART 1. Each pulse row against its own dark wait','cubic':'PART 2. Waits drawn as a cubic through 0 to 30','bend':'PART 2. Waits drawn as a bend through 0 to 60'}
for w in TAB:
    print('\n'+NOTE[w])
    for ten in(True,False):
        a=count(TAB[w],ten); print(' patches of ten, every qubit in' if ten else ' patches of eight, the 12 left out')
        for two in(True,False):
            if a[True,two] or a[False,two]: print('  layouts with %s: 3 degrees or more in every run: lit %d of %d, dark %d of %d | past 1 degree and three errors in every run: lit %d of %d, dark %d of %d'%(('two runs or more' if two else 'one run',)+sum(((sum(f(v) for _,v in a[L,two]),len(a[L,two])) for f in(every,past) for L in(True,False)),())))
    for (c,l,q),v in sorted(x for two in(True,False) for x in count(TAB[w],True)[False,two] if every(x[1]) or past(x[1])): print('   dark and turned: %s q%d, layout %d with %d pulsed: %s, signal left after the last pulse %.2f or more'%(c,q,l,len(LAY[c,l][2]),', '.join('%.1f (%.1f)'%x[:2] for x in v),min(x[2] for x in v)))
print('\nPART 1 BY NAME, patch of ten lit, 3 degrees or more in every run')
for two in(True,False):
    for (c,l,q),v in sorted(x for x in count(TAB['own dark waits'],True)[True,two] if every(x[1])): print('  %s q%d, %d pulsed, %d runs: %s'%(c,q,len(LAY[c,l][2]),len(v),' '.join('%.1f'%x[0] for x in v)))
print('\nTHE 12 (q36 to q39, q76 to q79, q116 to q119), the middle turn of each layout')
for w in TAB:
    a=collections.defaultdict(list)
    for (c,l,q),v in TAB[w].items():
        if q in T12: u=up(q); P={up(m) for m in LAY[c,l][2]}; a[('both' if (u[0],u[1]+1) in P else 'only above') if u in P else 'only below' if (u[0],u[1]+1) in P else 'neither'].append((abs(np.median([x[0] for x in v])),c,q,l))
    print(NOTE[w]); [print('  %s: %d readings, 3 degrees or more %d, past 1 degree %d'%(k,len(a[k]),sum(x[0]>=3 for x in a[k]),sum(x[0]>1 for x in a[k]))+('' if k=='both' else ' | past 1: '+', '.join('%s q%d %.1f'%(x[1],x[2],x[0]) for x in sorted(a[k],reverse=True) if x[0]>1))) for k in('only above','only below','both','neither') if a[k]]
