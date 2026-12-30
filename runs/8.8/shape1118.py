# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""XTE J1118+480, 2000: the flicker's shape by visit, both sides of the turn, no model for the shape. Power in each octave of beat, as a share of the light squared (counter noise and background taken off). Then each visit against the way up's own mean curve, two stories with two numbers each:
 SLIDE: the whole curve moves to a faster beat and gets louder or fainter. FADE: nothing moves; the slow half and the fast half change loudness apart (split at the way up's middle beat).
If the beat really runs faster, every part moves together. If only the slow part fades, the middle beat goes up with nothing moving.
The counts are in 1/8 second, so the curve ends at 4 a second.
REPRODUCE: ~/repo/qvenv/bin/python -I -W ignore ~/work/second check/climbs/shape1118.py"""
import os,json; D=os.path.expanduser('~/work/second check/climbs/'); _m=__doc__; exec(open(D+'show.py').read().split("for SET in(")[0]); print(_m)
C=load(''); np=C['np']; W='XTE J1118+480 2000'; V=sorted([r for r in C['PK'] if r['climb']==W and r['pointing'] in C['META'] and float(r['l49'] or 0)>0],key=lambda r:float(r['mjd'])); ed=2.**np.arange(-8,2.01,1); cen=np.sqrt(ed[1:]*ed[:-1]); fine=2.**np.arange(-8,2.01,.5); fc=np.sqrt(fine[1:]*fine[:-1])
def curve(o,e):
    L,M,r,n,c=C['META'][o]; P=C['Z']['P_'+o]; f=np.arange(1,len(P)+1)/L; fr=C['P']['frac'](o); y=[];s=[]
    for a,b in zip(e[:-1],e[1:]):
        k=(f>=a)&(f<b)
        if k.sum()<1: y.append(np.nan); s.append(np.nan); continue
        y.append(((P[k]-2)/r).sum()/L/fr**2); s.append(P[k].mean()/r*np.sqrt(k.sum()/M)/L/fr**2)
    return np.array(y),np.array(s)
T=[]; print('shares are in thousandths of the light squared, one number an octave; error beside the total. Octaves start at (a second): '+' '.join('%.3g'%v for v in ed[:-1]))
B=json.load(open(D+'beats.json')); top=max(V,key=lambda r:float(r['l49'])); t0=float(top['mjd'])
for r in V:
    o=r['pointing']; y,s=curve(o,ed); yf,sf=curve(o,fine); cu=np.cumsum(np.nan_to_num(yf)); q=[np.exp(np.interp(p*cu[-1],np.maximum.accumulate(cu),np.log(fine[1:]))) for p in(.25,.5,.75)]
    T.append((float(r['mjd'])-t0,r['part'],np.log10(float(r['l49'])),y,s,yf,sf,q,o)); print('  %-4s %-15s day %+5.1f light %.1f | '%(r['part'],o,T[-1][0],float(r['l49']))+' '.join('%4.0f'%(1e3*v) if v==v else '   -' for v in y)+' | total %.0f +- %.0f | a quarter, half, three quarters of the power under %.3f %.3f %.3f | reader %.3f'%(1e3*np.nansum(y),1e3*np.sqrt(np.nansum(s**2)),*q,10**B[o][0]))
up=[a for a in T if a[1]=='up']; dn=[a for a in T if a[1]=='down']; lo,hi=min(a[2] for a in up)-.03,max(a[2] for a in up)+.03; dn=[a for a in dn if lo<=a[2]<=hi]
def mean(S,i,j): w=1/np.array([a[j]**2 for a in S]); w=w/np.nansum(w,0); return np.nansum(w*np.array([a[i] for a in S]),0)
def avg(S,i): return np.nanmean([a[i] for a in S],0),np.nanstd([a[i] for a in S],0,ddof=1)/np.sqrt(len(S))
late=[a for a in dn if a[0]>20]; early=[a for a in dn if a[0]<=20]
print('\nSHARE PER OCTAVE, plain mean of visits (error = spread between visits)'); print('  octave from      '+' '.join('%8.3g'%v for v in ed[:-1]))
for n,S in(('up %d'%len(up),up),('down to day 20, %d'%len(early),early),('down after, %d'%len(late),late)): m,e=avg(S,3); print('  %-18s'%n+' '.join('%4.1f+-%-3.1f'%(1e3*a,1e3*b) for a,b in zip(m,e)))
mu,eu=avg(up,3); md,ed_=avg(late,3); print('  late down over up '+' '.join('   x%.2f '%(a/b) for a,b in zip(md,mu)))
print('  points the power sits under, a quarter / half / three quarters: '+' | '.join('%s %.3f %.3f %.3f'%((n,)+tuple(np.exp(np.mean([np.log(a[7]) for a in S],0)))) for n,S in(('up',up),('down early',early),('down late',late))))
tm=avg(up,5)[0]; lf=np.log2(fc); use=(fc>2**-7.5)&(fc<4)
from numpy import interp
mid=np.log2(np.exp(np.mean([np.log(a[7][1]) for a in up])))
def slide(y,s,tm=tm):
    best=None
    for d in np.arange(-1.5,2.01,.02):
        ok=np.isfinite(tm); t=interp(lf-d,lf[ok],tm[ok]); k=use&(lf-d>=lf[1])&(lf-d<=lf[-1])&np.isfinite(t+y+s)&(s>0); w=1/(s[k]**2+(.1*t[k])**2); A=(w*t[k]*y[k]).sum()/(w*t[k]**2).sum(); c=(w*(y[k]-A*t[k])**2).sum()*use.sum()/k.sum()
        if best is None or c<best[0]: best=(c,d,A)
    return best
def fade(y,s,tm=tm):
    c=0; A=[]
    for k in(use&(lf<mid),use&(lf>=mid)): k=k&np.isfinite(tm+y+s)&(s>0); w=1/(s[k]**2+(.1*tm[k])**2); a=(w*tm[k]*y[k]).sum()/(w*tm[k]**2).sum(); A.append(a); c+=(w*(y[k]-a*tm[k])**2).sum()
    return c,A[0],A[1]
print('\nEACH VISIT AGAINST THE WAY UP (its own row left out of the mean on the way up). %d half octaves, 10 in 100 of play a point; lower miss is better'%use.sum()); Q=[]
for a in up+dn:
    t=avg([b for b in up if b is not a],5)[0]; sl,fd=slide(a[5],a[6],t),fade(a[5],a[6],t); Q.append((a,sl,fd)); print('  %-4s day %+5.1f light %.1f | SLIDE x%.2f in beat, power x%.2f, miss %5.1f | FADE slow half x%.2f, fast half x%.2f, miss %5.1f | %s'%(a[1],a[0],10**a[2],2**sl[1],sl[2],sl[0],fd[1],fd[2],fd[0],'slide' if sl[0]<fd[0]-2 else 'fade' if fd[0]<sl[0]-2 else 'even'))
for n,k in(('up',lambda a:a[1]=='up'),('down to day 20',lambda a:a[1]=='down' and a[0]<=20),('down after day 20',lambda a:a[1]=='down' and a[0]>20)):
    v=[q for q in Q if k(q[0])]; print('  == %-18s %2d visits: slide x%.2f (spread x/ %.2f), its power x%.2f | fade slow x%.2f, fast x%.2f | total miss slide %.0f, fade %.0f'%(n,len(v),2**np.mean([q[1][1] for q in v]),2**np.std([q[1][1] for q in v]),np.mean([q[1][2] for q in v]),np.mean([q[2][1] for q in v]),np.mean([q[2][2] for q in v]),sum(q[1][0] for q in v),sum(q[2][0] for q in v)))

print("\n===== THE NARROW RING, timed by itself in each visit: two wide humps (slow, fast) and one narrow ring, fitted to the raw spectrum. Ring searched from .04 to .25 a second")
from scipy.optimize import minimize
lz=lambda f,c:2/np.pi*c/(c*c+f*f); O=[]
for a in up+dn:
    o=a[8]; L,M,r,n,c=C['META'][o]; P=C['Z']['P_'+o]; f=np.arange(1,len(P)+1)/L; k=f<3.9; f,p=f[k],P[k]; fr2=C['P']['frac'](o)**2
    def mod(v,ring=True):
        y=2+r*fr2*(np.exp(v[0])*lz(f,np.exp(v[1]))+np.exp(v[2])*lz(f,np.exp(v[3])))
        if ring: f0=np.exp(v[5]); w=f0/2/np.exp(v[6]); y=y+r*fr2*np.exp(v[4])*w/np.pi/((f-f0)**2+w*w)
        return y
    def nll(v,ring=True):
        if np.any(np.abs(v)>12) or (ring and (not .04<=np.exp(v[5])<=.25 or not 1.5<=np.exp(v[6])<=15)): return 1e12
        m=mod(v,ring); return M*(p/m+np.log(m)).sum()
    b0=min((minimize(nll,[np.log(.12),np.log(s0),np.log(.12),np.log(1.5)],args=(False,),method='Nelder-Mead',options=dict(maxiter=4000,maxfev=6000)) for s0 in(.03,.08)),key=lambda q:q.fun)
    b=min((minimize(nll,list(b0.x)+[np.log(.02),np.log(f0),np.log(4)],method='Nelder-Mead',options=dict(maxiter=8000,maxfev=12000,xatol=1e-4,fatol=1e-3)) for f0 in(.06,.08,.1,.13,.17)),key=lambda q:q.fun)
    g=np.exp(np.linspace(np.log(.04),np.log(.25),45)); pr=[]
    for f0 in g: h=lambda u:nll(np.r_[u[:5],np.log(f0),u[5]]); pr.append(min(minimize(h,np.r_[b.x[:5],b.x[6]],method='Nelder-Mead',options=dict(maxiter=900,maxfev=1200)).fun,1e11))
    pr=np.array(pr); ok=g[pr<=max(b.fun,0*b.fun+b.fun)+1.92]; lo_,hi_=(ok.min(),ok.max()) if len(ok) else (np.exp(b.x[5]),)*2; st=min(1.0364,1.0364); e=max(np.log10(hi_*st/(lo_/st))/3.92,.004); d=2*(b0.fun-b.fun); O.append((a,b.x[5]/np.log(10),e,d,np.exp(b.x),lo_,hi_)); v=np.exp(b.x)
    print('  %-4s day %+5.1f light %.1f | ring %.4f [%.3f, %.3f], width f/%.1f, share %.0f, ring there by %5.1f | slow hump %.3f share %.0f | fast hump %.2f share %.0f'%(a[1],a[0],10**a[2],v[5],lo_,hi_,v[6],1e3*v[4],d,*(lambda A:(A[0][0],1e3*A[0][1],A[1][0],1e3*A[1][1]))(sorted([(v[1],v[0]),(v[3],v[2])]))))
x=np.array([q[0][2] for q in O]); t=np.array([q[0][0] for q in O]); y=np.array([q[1] for q in O]); e=np.array([q[2] for q in O]); D_=np.array([q[3] for q in O]); dnk=np.array([q[0][1]=='down' for q in O],float)
for nm,k in(('every visit',D_>-1),('ring seen well, by 12 or more',D_>=12)):
    if k.sum()<8: print('  %s: %d visits, too few'%(nm,k.sum())); continue
    d,ee,_=two(np,x[k],y[k],e[k],dnk[k]); b=C['line'](t[k],y[k],e[k]); bu=C['line'](t[k&(dnk==0)],y[k&(dnk==0)],e[k&(dnk==0)]); bd=C['line'](t[k&(dnk==1)],y[k&(dnk==1)],e[k&(dnk==1)]); f=lambda q,u=30:'x%.2f [%.2f, %.2f]'%tuple(10**(u*(q[0]+z*q[2])) for z in(0,-1.96,1.96)); print('  == ring, %s (%d): same light, down over up x%.2f [%.2f, %.2f] | per 30 days, all %s, stray x/ %.2f; going up alone %s; coming down alone %s'%(nm,k.sum(),10**d,10**(d-1.96*ee),10**(d+1.96*ee),f(b),10**b[1],f(bu),f(bd)))

print("\n===== WHAT THE RING FOLLOWS. Each line: ring = one thing to its own power, alone; then with light in as well. Lower stray is better; score higher is better; every visit in")
col=np.log10([float(next(r['color'] for r in V if r['pointing']==q[0][8])) for q in O]); i=np.argsort(t); lin=10**x; gb=np.zeros(len(t)); gb[i]=np.r_[0,np.cumsum(np.diff(t[i])*(lin[i][1:]+lin[i][:-1])/2)]/48
def ft(cols,k=None,yy=None,ee=None):
    yy=y if yy is None else yy; ee=e if ee is None else ee; k=np.ones(len(yy),bool) if k is None else k; X=np.stack([np.ones(len(yy))]+cols,1); s_=.05
    for _ in range(15): w=1/(ee[k]**2+s_**2); b=np.linalg.lstsq(X[k]*np.sqrt(w)[:,None],yy[k]*np.sqrt(w),rcond=None)[0]; r=yy[k]-X[k]@b; s_=np.sqrt(max((w*(r**2-ee[k]**2)).sum()/w.sum(),1e-6))
    v=ee[k]**2+s_**2; return b,s_,-.5*(r**2/v+np.log(v)).sum(),X
ST=(('light',[x]),('color',[col]),('days',[t/30]),('light gone by',[gb/30]),('light + color',[x,col]),('light + days',[x,t/30]),('light + light gone by',[x,gb/30]),('light + color + days',[x,col,t/30]))
RL=np.array([B[q[0][8]][0] for q in O]); RE=np.array([B[q[0][8]][1] for q in O]); SH=np.log10([sorted([(q[4][1],0),(q[4][3],0)])[0][0] for q in O]); FH=np.log10([sorted([(q[4][1],0),(q[4][3],0)])[1][0] for q in O]); ones=np.full(len(O),.04)
for nm,yy,ee in(('THE RING',y,e),("the beat with half the power under it",RL,RE),('the slow hump',SH,ones),('the fast hump',FH,ones)):
    print('  %s'%nm)
    for n,c in ST: b,s_,l,X=ft(c,None,yy,ee); print('    %-24s stray x/ %.3f, score %6.1f | %s'%(n,10**s_,l,', '.join('%+.3f'%v for v in b[1:])))
k=dnk==0
print('  THE RING, TOLD AHEAD from the way up alone (17 visits) to the 18 coming down: '+' | '.join('%s: misses by x%.2f in the middle, x%.2f typical'%(n,10**np.median((y-X@b)[~k]),10**np.sqrt(np.average((y-X@b)[~k]**2,weights=1/(e[~k]**2+.03**2)))) for n,c in ST[:4] for b,s_,l,X in[ft(c,k)]))
g=np.random.default_rng(1118); G=(np.floor((t-t.min())/3)).astype(int); u=np.unique(G); z=[]
for _ in range(1000):
    j=np.concatenate([np.flatnonzero(G==v) for v in g.choice(u,len(u))]);
    if np.ptp(t[j])>20: z.append([ft([c],None,y[j],e[j])[2] if False else 0 for c in()] or C['line'](t[j],y[j],e[j])[0]*30)
print('  days, whole 3-day groups redrawn (%d groups): x%.2f per 30 days [%.2f, %.2f]'%((len(u),10**np.median(z))+tuple(10**np.quantile(z,(.025,.975)))))
print('  how the days clock runs: '+' | '.join('day %d to %d x%.2f per 30 [%.2f, %.2f], %d visits'%((a_,b_)+tuple(10**(30*(q[0]+m*q[2])) for m in(0,-1.96,1.96))+(kk.sum(),)) for a_,b_ in((-26,-8),(-8,10),(10,30),(30,60)) for kk in[(t>=a_)&(t<b_)] for q in[C['line'](t[kk],y[kk],e[kk])]))
