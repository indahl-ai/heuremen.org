# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os,random,math
here=os.path.dirname(os.path.abspath(__file__))
P={};C={}
for l in open(os.path.join(here,'filter_points.txt')):
    if l[0]=='#': continue
    t=l.rstrip('\n').split('\t')
    n=lambda s:None if s=='.' else float(s)
    if len(t)==12: P.setdefault((int(t[1]),t[3]),{})[round(float(t[6]))]=dict(when=t[2],lo=n(t[4]),hi=n(t[5]),E=n(t[6]),mark=n(t[7]),a=n(t[8]),b=n(t[9]),lim=t[10]=='1',res=n(t[11]))
    elif len(t)==5: C.setdefault((int(t[1]),t[2]),{})[round(float(t[3]))]=float(t[4])
BINS=[488,595,750,961]
def err(p):
    if p['mark'] is None: return None
    if p['lim']: return p['mark']/2
    return p['b']-p['mark']
print('A. DOES THE READING HOLD TOGETHER?')
bad=[];k=0
for (f,flt),d in sorted(P.items()):
    for e,p in d.items():
        c=C[(f,'both')].get(e)
        if c and p['mark'] and not p['lim']:
            k+=1; r=(p['mark']-c)/err(p)
            if abs(r-p['res'])>.08: bad.append((f,flt,e,round(r,2),p['res']))
print(f'  (point - curve)/error worked out from the top panel, against the value drawn in the lower panel: {k-len(bad)} of {k} within .08.')
for b in bad: print('   off: fig %d filter %s %d keV: top panel %.2f, lower panel %.2f'%b)
print('  drawn limit against the unfiltered error in the same band (2.0 = the limit is two errors):')
for (f,flt),d in sorted(P.items()):
    for e,p in d.items():
        if p['lim']: print(f'   fig {f} {e} keV: {p["mark"]/err(P[(f,"no")][e]):.2f}')
def fill(f,flt,e):
    ""
    p=P[(f,flt)][e]; s=err(p); how='read'
    if s is None: s=err(P[(f,'no')][e]); how='no point drawn, error borrowed from the unfiltered one'
    elif p['lim']: how='drawn as a limit, worked back from the lower panel'
    return p['res']*s,s,how
print('\nB. BAND BY BAND, keV^2/(cm2 s keV). extra = above the smooth curve.')
for f in (1,2,3,4):
    print(f'  FIG {f}, {P[(f,"no")][595]["when"]}')
    for e in BINS:
        a=fill(f,'no',e); b=fill(f,'yes',e); p=P[(f,'no')][e]
        cv=C[(f,'both')].get(e); cv=cv if cv else p['mark']-a[0]
        print(f'   {p["lo"]:.0f}-{p["hi"]:.0f} keV: curve {cv:.3g} | no filter {p["mark"]:.3g}, extra {a[0]:.3g} (err {a[1]:.2g}, {p["res"]:.1f} errors) | filter: extra {b[0]:.3g} (err {b[1]:.2g}, {P[(f,"yes")][e]["res"]:.1f} errors) [{b[2]}]')
def q(v): v=sorted(v); return v[int(.025*len(v))],v[int(.975*len(v))]
def share(a,sa,b,sb,rho,seed,n=20000):
    R=random.Random(seed); o=[]
    for _ in range(n):
        x=R.gauss(0,1); y=rho*x+math.sqrt(1-rho*rho)*R.gauss(0,1)
        d=a+sa*x
        if d>0: o.append((b+sb*y)/d)
    return q(o),n-len(o)
def show(a,sa,b,sb):
    print(f'     share that stays {b/a:.2f}')
    for rho in(0,.5,.9):
        r=[share(a,sa,b,sb,rho,s) for s in(1,2)]
        print(f'      if the two errors are {rho:.1f} shared: '+'; '.join(f'{x[0][0]:.2f} to {x[0][1]:.2f} (dropped {x[1]})' for x in r)+'  [middle 95 in 100 of 20,000 draws, seeds 1 and 2]')
print('\nC. THE BAND THAT HOLDS 511 AND 600, 540 to 650 keV')
for f in(1,2,3,4):
    a,b=fill(f,'no',595),fill(f,'yes',595); print(f'   fig {f} {P[(f,"no")][595]["when"]}: extra {a[0]:.3g} ({a[1]:.2g}) then {b[0]:.3g} ({b[1]:.2g})'); show(a[0],a[1],b[0],b[1])
print('\nD. ALL FOUR BANDS TOGETHER, 436 to 1000 keV: extra energy per cm2 per s = sum of extra/E x band width, keV/(cm2 s)')
for f in(1,2,3,4):
    o=[]
    for flt in('no','yes'):
        S=V=0
        for e in BINS:
            p=P[(f,flt)][e]; w=(p['hi']-p['lo'])/math.sqrt(p['hi']*p['lo']); x=fill(f,flt,e); S+=x[0]*w; V+=(x[1]*w)**2
        o+=[S,math.sqrt(V)]
    print(f'   fig {f} {P[(f,"no")][595]["when"]}: no filter {o[0]:.3g} ({o[1]:.2g}, {o[0]/o[1]:.1f} errors) | filter {o[2]:.3g} ({o[3]:.2g}, {o[2]/o[3]:.1f} errors)'); show(*o)
print('\nE. HOW OFTEN WOULD PLAIN SCATTER GIVE A FILTERED BAND THIS HIGH?')
one=lambda z:.5*math.erfc(z/math.sqrt(2))
A=[(P[(f,'yes')][e]['res'],f,e) for f in(1,2,3,4) for e in BINS]
z,f,e=max(A); print(f'   highest of the {len(A)} filtered bands: fig {f}, {e} keV, {z:.2f} errors. One band: {one(z):.4f}. Best of 4 in one look: {1-(1-one(z))**4:.3f}. Best of 12 in the three short looks: {1-(1-one(z))**12:.3f}.')
print('   filtered bands above the curve:',sum(r>0 for r,_,_ in A),'of',len(A),'; unfiltered:',sum(P[(f,'no')][e]['res']>0 for f in(1,2,3,4) for e in BINS),'of',len(A))
print('\nF. EVERY FILTERED BAND, errors over the curve:')
for f in(1,2,3,4): print('   fig',f,[P[(f,'yes')][e]['res'] for e in BINS],' no filter',[P[(f,'no')][e]['res'] for e in BINS])
print('\nG. WHAT THE FILTER TOOK OUT (section D, no filter minus filter), beside the X-rays at 98 keV in the same look')
for f in(1,2,3,4):
    t=[sum(fill(f,flt,e)[0]*(P[(f,flt)][e]['hi']-P[(f,flt)][e]['lo'])/math.sqrt(P[(f,flt)][e]['hi']*P[(f,flt)][e]['lo']) for e in BINS) for flt in('no','yes')]
    x=min(P[(f,'no')].values(),key=lambda p:abs(p['E']-98)); print(f'   fig {f}: taken out {t[0]-t[1]:.3g}, X-rays {x["mark"]:.4g} at {x["E"]:.0f} keV, ratio {(t[0]-t[1])/x["mark"]:.3f}')
