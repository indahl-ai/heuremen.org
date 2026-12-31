# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""NGC 1068: the neutrinos' energy over the gamma rays' energy, with two other teams' gamma-ray readings. Both teams use the Fermi telescope. Our sums, defined after the data.
Neutrinos: arXiv:2211.09972, 5.0e-11 per TeV per cm2 per second at 1 TeV for one kind, falling with power 3.2, summed from 1.5 to 15 TeV, times three kinds.
Each table row is energy per cm2 per second per e-fold of energy, so a row's share is its value times ln(top/bottom). Errors are the gamma rays' own, one standard error, added in quadrature. The neutrino error (about 40%) is not in them.
Usage: python3 two_more.py       (plain python3)"""
from math import log
print(__doc__); ERG=1.602177
nu=3*5.0e-11*(1.5**-1.2-15**-1.2)/1.2*ERG; print('neutrinos, three kinds, 1.5 to 15 TeV: %.2e erg per cm2 per second'%nu)
print('\narXiv:2307.02333, table 1, page 3 (14.3 years). GeV from, to | value, up, down in 1e-12 erg per cm2 per second, or a 95% limit')
T=[(.02,.05,3.20,None,None),(.05,.1,2.13,.60,.60),(.1,.316228,1.56,.26,.26),(.316228,1,1.49,.15,.15),(1,3.16228,.870,.106,.112),(3.16228,10,.499,.107,.121),(10,31.6228,.586,.167,.203),(31.6228,100,.190,None,None),(100,1000,.495,.336,.481)]
for r in T: print('  %-8.3g %-8.3g %s'%(r[0],r[1],'under %.2f'%r[2] if r[3] is None else '%.3f +%.3f -%.3f'%r[2:]))
def s(lo,hi,lim):
    v=u=d=0
    for a,b,x,p,m in T:
        if a<lo*.999 or b>hi*1.001: continue
        w=log(b/a)
        if p is None: v+=w*x if lim else 0
        else: v+=w*x; u+=(w*p)**2; d+=(w*m)**2
    return v*1e-12,u**.5*1e-12,d**.5*1e-12
for lab,lo,hi,lim in (('0.1 to 100 GeV, the limit counted as nothing',.1,100,0),('0.1 to 100 GeV, the limit at its full size',.1,100,1),('0.05 to 100 GeV, the limit counted as nothing',.05,100,0),('0.02 to 100 GeV, both limits at full size',.02,100,1),('0.02 to 1000 GeV, both limits at full size',.02,1000,1)):
    v,u,d=s(lo,hi,lim); print('%-48s gamma %.2e, ratio %.1f (%.1f to %.1f), rounded %.0f (%.0f to %.0f)'%(lab,v,nu/v,nu/(v+u),nu/(v-d),nu/v,nu/(v+u),nu/(v-d)))
print('\narXiv:2307.05142, table 1, page 2 (14.7 years). Photons per cm2 per second from 0.1 to 500 GeV, and the power they fall with')
def ef(F,G): c=F*(G-1)/(.1**(1-G)-500**(1-G)); return c*(.1**(2-G)-100**(2-G))/(G-2)*ERG*1e-3 if abs(G-2)>1e-6 else c*log(1000)*ERG*1e-3
for n,F,dF,G,dG in (('all the data',10.2,1.1,2.36,.06),('the other times',10.6,1.2,2.43,.06),('first harder half-year',9.1,3.8,2.02,.18),('second harder half-year',7.1,2.8,1.85,.17)):
    v=ef(F*1e-9,G); lo,hi=nu/ef((F+dF)*1e-9,G-dG),nu/ef((F-dF)*1e-9,G+dG)
    print('  %-24s flux %.1f (%.1f), power %.2f (%.2f): ratio %.0f, or %.0f to %.0f with both errors at their ends'%(n,F,dF,G,dG,nu/v,lo,hi))
