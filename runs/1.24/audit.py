# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,io,contextlib,re,numpy as np
H=os.path.expanduser('~/'); two={'fez':set(),'kingston':{146},'marrakesh':{130}}; weak={'fez':{72},'kingston':{146},'marrakesh':{130,94,76,82}}; none={c:set() for c in two}

p=H+'work/check_m/last_ride/h03/turns.py'; s=open(p).read(); line=[x for x in s.split('\n') if x.startswith('LEFT=')][0]
extra="""    big=ok&(abs(8*k)>30); clr=big&(abs(8*k)>3*8*ek)&(e<20); BIG=globals().setdefault('BIG',[]); BIG.append((int((land&big).sum()),int(big.sum()),int((land&clr).sum()),int(clr.sum()),int((ok&~land).sum())))
    ROW=globals().setdefault('ROW',{}); ROW[c]=dict(S=list(S),k=k,l=l,t=t,e=e,d=d,land=land,D8=abs(Y['D',8]),M8=abs(Y['M',8]),back=back,D8a=abs(Z['D',8]),k21=abs(r[8]))
"""
s2=s.replace("    for a,b_ in x.items(): tot",extra+"    for a,b_ in x.items(): tot"); assert s2!=s
print('== 1.24, the next day at eight pulses');
for nm,L in (('everyone in',none),('q146 and q130 out',two),('all six weak out',weak)):
    g={'__name__':'x','__file__':p}; sys.argv=[p,'held']; b=io.StringIO()
    with contextlib.redirect_stdout(b): exec(compile(s2.replace(line,'LEFT='+repr(L)),p,'exec'),g)
    print('  %-20s'%nm,b.getvalue().strip().split('\n')[-1],'| called over 30: land %d of %d; and clear: %d of %d | misses by chip %s'%(*[sum(x[i] for x in g['BIG']) for i in range(4)],[x[4] for x in g['BIG']]))
    if nm=='everyone in': ROW=g['ROW']
for c in weak:
    r=ROW[c]
    for q in sorted(weak[c]):
        if q in r['S']: i=r['S'].index(q); print('    %s q%d: called %+.0f, read %+.0f, error %.0f, %s | wait arrow 21 Oct %.2f, 22 Oct %.2f, pulsed %.2f'%(c,q,r['k'][i]*8,r['t'][i],r['e'][i],'lands' if r['land'][i] else 'misses',r['D8a'][i],r['D8'][i],r['M8'][i]))
        else: print('    %s q%d: a pulsed qubit, not one of the 351'%(c,q))
print('== 1.10, turn more than the cap (turns from the 21 Oct run, read by IBM, held seats out as on the page)'); cap={'fez':1.5,'kingston':1.3,'marrakesh':2.0}; HOLD={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{13,15,84,86,113,115,144}}
for c in cap:
    r=ROW[c];
    for nm,L in (('as on the page',none),('q146/q130 out',two),('weak out',weak)): u=np.array([q not in HOLD[c]|L[c] for q in r['S']]); print('  ',c,nm,(abs(r['k'][u])>cap[c]).sum(),'of',u.sum(),end=' |')
    print()
print('== 1.34, single-qubit loss called from 21 Oct for eight pulses on 22 Oct (root mean square miss)')
for nm,L in (('all 351',none),('q146 and q130 out',two),('all weak out',weak),('fez q148 and kingston q146 out',{'fez':{148},'kingston':{146},'marrakesh':set()})):
    D,M,l=[np.concatenate([ROW[c][x][np.array([q not in L[c] for q in ROW[c]['S']])] for c in ROW]) for x in ('D8','M8','l')]; f=lambda x:np.sqrt(np.mean(x**2)); K=M/D; lz=np.minimum(l,0)
    print('  %-32s n %d | share kept: no loss %.3f, called %.3f | signal: no loss %.3f, called %.3f, called held at zero %.3f | average-size miss in share %.3f %.3f'%(nm,len(D),f(K-1),f(K-np.exp(8*l)),f(M-D),f(M-D*np.exp(8*l)),f(M-D*np.exp(8*lz)),abs(K-1).mean(),abs(K-np.exp(8*l)).mean()))
print('== 1.12, started excited less started low, per pulse, middle of all (its own run, 21 Oct late, read by IBM)')
from load import *
def ex(c):
    J=json.load(open(A+f'deciding_runs/job_excitation_ibm_{c}.json')); W=np.load(A+f'deciding_runs/raw_excitation_ibm_{c}.npz'); S=J['info']['S']; a=collections.defaultdict(list)
    for i,m in enumerate(J['meta']): a[m['mode'],m['N'],m['setting'][0]].append((1-2.*bits(W[f'fin_{i}'],117)).mean(0))
    z=lambda m,N:np.mean(a[m,N,'X'],0)+1j*np.mean(a[m,N,'Y'],0); return np.array(S),z
wr=lambda x:(x+180)%360-180
for c in weak:
    S,z=ex(c); an=lambda x:np.degrees(np.angle(x)); G=wr(an(z('M1',8)/z('D1',8))-an(z('M0',8)/z('D0',8)))/8; G4=wr(an(z('M1',4)/z('D1',4))-an(z('M0',4)/z('D0',4)))/4
    print('  ',c,' | '.join('%s: at 8 %+.3f, at 4 %+.3f (n %d)'%(nm,np.median(G[u]),np.median(G4[u]),u.sum()) for nm,L in (('all',none),('two out',two),('weak out',weak)) for u in [np.array([q not in L[c] for q in S])]),'| wait arrows at 4:',[(q,round(float(abs(z('D0',4))[list(S).index(q)]),2)) for q in sorted(weak[c]) if q in S])
