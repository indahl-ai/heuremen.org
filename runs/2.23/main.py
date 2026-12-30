# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np, itertools, sys
from load import *
rng=np.random.default_rng(1230); med=np.nanmedian
HOLD={'kingston':{84,86,144},'marrakesh':{13,15,84,86,113,115,144}}
def deb(z,s): return np.sqrt(np.clip(abs(z)**2-2*s**2,1e-6,None))
def stats(z,s):
    a=deb(z,s); l=-np.log(a[:,1]/a[:,0]); sl=np.sqrt((s[:,1]/a[:,1])**2+(s[:,0]/a[:,0])**2)
    return dict(l4=l[0],l8=l[1],rate=100*(4*l[0]+8*l[1])/80,er=100*np.sqrt((4*sl[0])**2+(8*sl[1])**2)/80,sig=a[0,0]-a[0,1],k4=a[0,1]/a[0,0],turn=np.degrees(np.angle(z[0,1]/z[0,0]))/4,t8=np.angle(z[1,1]/z[1,0],deg=True),et=np.degrees(sl[0])/4,D4=a[0,0],D8=a[1,0],M4=a[0,1],M8=a[1,1],s8=s[1,1])
def boot(f,n,B=2000): b=[f(rng.integers(0,n,n)) for _ in range(B)]; return tuple(np.nanpercentile(b,[2.5,97.5]))
rk=lambda v:np.argsort(np.argsort(v)); res={}
for c in ('marrakesh','kingston'):
    S,E,o,D=runs(c); o.pop('IQ'); O={}
    for k,(z,s,i) in o.items(): O[k]=stats(z.conj() if k[:4] in('deci','exc_') else z,s)
    Dy=[stats(z,s) for _,z,s,_ in D]; F=lambda L,k:np.array([x[k] for x in L]); later={k:med(F(Dy,k),0) for k in Dy[0]}
    G={'21 Oct (4 runs)':[k for k in O if '21 Oct' in k],'22 Oct (2 runs)':['length L1','dd off 22 Oct'],'control alone':['control 21 Oct'],'all six':list(O)}
    B={g:{k:med(F([O[r] for r in R],k),0) for k in later} for g,R in G.items()}; res[c]=(S,O,Dy,later,B)
    ok=(later['D4']>.15)&(B['all six']['D4']>.15); H=np.array([x in HOLD[c] for x in S]); print('\n########',c,'readable',ok.sum(),'of',len(S),'| not:',S[~ok].tolist())
    print('run by run, names turning 5 to 20 a pulse in 21 Oct: middle size of turn, and later over it'); band=ok&(abs(B['21 Oct (4 runs)']['turn'])>5)&(abs(B['21 Oct (4 runs)']['turn'])<20)
    for r in O: print('   %-22s'%r,'size %.2f'%med(abs(O[r]['turn'][band])),'| later over it %.2f'%med(abs(later['turn'])[band]/abs(O[r]['turn'][band])),'| middle loss rate of all %.2f'%med(O[r]['rate'][ok]))
    for a,b in ((0,10),(10,20),(20,30)): print('   daily %s to %s'%(D[a][0],D[b-1][0]),'size %.2f'%med(abs(med(F(Dy[a:b],'turn'),0))[band]),'| middle loss rate of all %.2f'%med(med(F(Dy[a:b],'rate'),0)[ok]))
    print('TURN, later over before, by which October and which names (n, middle ratio, 95%, sum ratio, slope through zero):')
    for g in B:
        for pick in ('before','later','both'):
            x=B[g]['turn'];y=later['turn']; P={'before':abs(x),'later':abs(y),'both':np.sqrt(abs(x*y))}[pick]; m=np.flatnonzero(ok&(P>5)&(P<20)); q=y[m]/x[m]; lo,hi=boot(lambda i:med(q[i]),len(m))
            print('   %-16s picked on %-7s n %2d  %.2f (%.2f to %.2f)  sum %.2f  opposite sign %d  shrank %d'%(g,pick,len(m),med(q),lo,hi,abs(y[m]).sum()/abs(x[m]).sum(),(q<0).sum(),(abs(q)<1).sum()))
    print('LOSS, later over before:')
    for g in B:
        kb,kl=B[g]['k4'],later['k4']
        for lab,P in (('October alone',ok&(kb<.95)),('daily alone',ok&(kl<.95)),('both',ok&(kb<.95)&(kl<.95)),('either',ok&((kb<.95)|(kl<.95))),('both, set-aside out',ok&(kb<.95)&(kl<.95)&~H)):
            m=np.flatnonzero(P); r=later['rate'][m]/B[g]['rate'][m]; sg=later['sig'][m]/B[g]['sig'][m]; lo,hi=boot(lambda i:med(r[i]),len(m));
            print('   %-16s losers from %-20s n %2d | rate %.2f (%.2f to %.2f), sum %.2f, lost less %d | signal %.2f, sum %.2f'%(g,lab,len(m),med(r),lo,hi,later['rate'][m].sum()/B[g]['rate'][m].sum(),(r<1).sum(),med(sg),later['sig'][m].sum()/B[g]['sig'][m].sum()))

    ro=list(O); t=[];tt=[];ns=[]; ev=np.arange(len(Dy))%2==0
    for p in ro:
        rest=[O[r] for r in ro if r!=p]; bb=med(F(rest,'rate'),0); bt=med(F(rest,'turn'),0)
        for h in (ev,~ev):
            dp=med(F([d for d,x in zip(Dy,h) if x],'k4'),0); dl=[d for d,x in zip(Dy,~h) if x]; m=ok&(O[p]['k4']<.95)&(dp<.95); t.append(med(med(F(dl,'rate'),0)[m]/bb[m])); ns.append(m.sum())
            m=ok&(abs(O[p]['turn'])>5)&(abs(O[p]['turn'])<20); tt.append(med(med(F(dl,'turn'),0)[m]/bt[m]))
    print('PICKED ON OTHER RUNS THAN THOSE READ: loss rate ratio %.2f to %.2f, middle %.2f (names %d to %d) | turn ratio %.2f to %.2f, middle %.2f'%(min(t),max(t),med(t),min(ns),max(ns),min(tt),max(tt),med(tt)))

    a,b=B['21 Oct (4 runs)'],B['22 Oct (2 runs)']; m=ok&((a['k4']<.95)|(b['k4']<.95)); print('22 Oct over 21 Oct: loss rate middle %.2f, sum %.2f on %d names | turn %.2f on %d'%(med(b['rate'][m]/a['rate'][m]),b['rate'][m].sum()/a['rate'][m].sum(),m.sum(),med((b['turn']/a['turn'])[band]),band.sum()))

    g=B['all six']; sd=np.std(F([O[r] for r in O],'rate'),0,ddof=1)/np.sqrt(len(O)); sl=np.std(F(Dy,'rate'),0,ddof=1)/np.sqrt(len(Dy)); st=np.std(F([O[r] for r in O],'turn'),0,ddof=1)/np.sqrt(len(O)); m=np.flatnonzero(ok&((g['k4']<.95)|(later['k4']<.95))); m=m[np.argsort(-g['rate'][m])]
    print('NAMES (loss in 100 a pulse, before +- , later +-, ratio | turn before +-, later, ratio | kept at 4 before, later | loss 4-only, 8-only before > later | arrow left at 8 under pulses before, later | turn at eight before > later)')
    for i in m: print('   q%-4d%s %6.1f+-%.1f %6.1f+-%.1f  x%.2f | %+6.1f+-%.1f %+6.1f x%+.2f | %.2f %.2f | %5.1f %5.1f > %5.1f %5.1f | %.3f %.3f | %+.0f > %+.0f'%(S[i],'H' if H[i] else ' ',g['rate'][i],sd[i],later['rate'][i],sl[i],later['rate'][i]/g['rate'][i],g['turn'][i],st[i],later['turn'][i],later['turn'][i]/g['turn'][i],g['k4'][i],later['k4'][i],25*g['l4'][i],12.5*g['l8'][i],25*later['l4'][i],12.5*later['l8'][i],g['M8'][i],later['M8'][i],g['t8'][i],later['t8'][i]))

    for lab,cut in (('loss over 1 in 100 and turn over 2 in October',1.),('loss over 2',2.)):
        m=np.flatnonzero(ok&(g['rate']>cut)&(later['rate']>.1)&(abs(g['turn'])>2)&(g['turn']*later['turn']>0)); x=np.log(abs(later['turn'][m]/g['turn'][m]));y=np.log(later['rate'][m]/g['rate'][m]); r=np.corrcoef(rk(x),rk(y))[0,1]; p=np.mean([abs(np.corrcoef(rk(x),rk(rng.permutation(y)))[0,1])>=abs(r) for _ in range(5000)]); lo,hi=boot(lambda i:np.corrcoef(rk(x[i]),rk(y[i]))[0,1],len(m)); print('SAME NAMES? %s: n %d, rank of turn change with loss change %.2f (%.2f to %.2f), by chance %.3f | middle turn x%.2f, loss x%.2f'%(lab,len(m),r,lo,hi,p,np.exp(med(x)),np.exp(med(y))))
        sh=y-x; print('    loss change over turn change, name by name: middle x%.2f, middle half x%.2f to x%.2f'%(np.exp(med(sh)),*np.exp(np.percentile(sh,[25,75]))))
    m=ok&(g['k4']>=.95)&(later['k4']>=.95); print('the rest: %d names, middle loss rate before %.2f, later %.2f; middle turn size %.2f, %.2f'%(m.sum(),med(g['rate'][m]),med(later['rate'][m]),med(abs(g['turn'][m])),med(abs(later['turn'][m]))))
