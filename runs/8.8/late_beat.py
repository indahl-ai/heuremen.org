# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""XTE J1118+480 in 2000: how long did its beat keep speeding up?
Reads late_beat_points.txt, in this folder, and nothing else.
Usage: python3 late_beat.py   (needs numpy and scipy)

RULER ONE fits the wide flicker with two smooth humps and adds a narrow peak at one beat. The peak's size may come out positive or negative.
RULER TWO fits nothing. It takes the power from 0.165 to 0.205 cycles a second and divides it by a straight line, on log scales, through the power on either side. 1 means no beat.
Both rulers were chosen after the data were seen. Errors are one standard error."""
import os,csv,numpy as np
from scipy.optimize import least_squares
BEAT=.19; NARROW=5
rows=[l.rstrip('\n').split('\t') for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'late_beat_points.txt')) if l[0]!='#']
V=[r[1:] for r in rows if r[0]=='visit']; P={}
for r in rows:
    if r[0]=='power': P.setdefault(r[1],[]).append([float(x) for x in r[2:6]])
print(__doc__)
def day(s): y,m,d=s[:10].split('-'); return '%d %s'%(int(d),{'03':'March','04':'April','05':'May','06':'June','07':'July'}[m])

print('\n1. THE 35 VISITS. The lowest and highest beat are steps on a grid, so a fitted beat can sit just outside them.'); A=[v for v in V if v[8]=='in the 35']; lt=np.array([float(v[3]) for v in A]); d=np.array([float(v[2]) for v in A])
for v in A: print('  %-17s %-9s day %5s  light %s  beat %s, from %s to %s, better by %5s%s'%(v[0],day(v[1]),v[2],v[3],v[4],v[5],v[6],v[7],'' if float(v[7])>=12 else '  (not seen well)'))
print('  %d visits, %s to %s 2000. Light from %.2f to %.2f, a factor of %.2f.'%(len(A),day(A[0][1]),day(A[-1][1]),lt.min(),lt.max(),lt.max()/lt.min()))
w=[v for v in A if float(v[7])>=12]; print('  Seen well in %d. The first of those: %s, %s. The last: %s, %.3f.'%(len(w),day(w[0][1]),w[0][4],day(w[-1][1]),float(w[-1][4])))
k=[v for v in A if v[0]=='50137-01-02-00'][0]; print('  From %s (beat %.3f, day %s) to %s (beat %.3f, day %s) is %.1f weeks.'%(day(k[1]),float(k[4]),k[2],day(w[-1][1]),float(w[-1][4]),w[-1][2],(float(w[-1][2])-float(k[2]))/7))
print('  Inside those dates, left out of the 35:')
for v in V:
    if v[8].startswith('left out'): print('    %s, %s, light %s, beat %s, better by %s: %s'%(v[0],day(v[1]),v[3],v[4],v[7],v[8]))

def hump(x,v): return sum(np.exp(v[i]+v[i+1])*2/np.pi/(x*x+np.exp(2*v[i+1])) for i in (0,2))
ED=np.geomspace(.004,3.9,70)
def bins(o):
    f,y,n,b=np.array(P[o]).T; X=[]
    for a,c in zip(ED[:-1],ED[1:]):
        q=(f>=a)&(f<c)
        if q.sum(): X.append((np.exp(np.log(f[q]).mean()),y[q].mean(),n[q].sum(),b[0]))
    return np.array(X).T
def one(o):
    x,y,n,b=bins(o); v=np.log([.13,.08,.045,1.])
    for _ in range(3): s=(hump(x,v)+b)/np.sqrt(n); v=least_squares(lambda u:(y-hump(x,u))/s,v).x
    s=(hump(x,v)+b)/np.sqrt(n); J=np.stack([(hump(x,v+h)-hump(x,v-h))/2e-4 for h in 1e-4*np.eye(4)],1); w=BEAT/2/NARROW; g=w/np.pi/((x-BEAT)**2+w*w)
    X=np.c_[J,g]/s[:,None]; C=np.linalg.pinv(X.T@X); return 1e3*(C@(X.T@((y-hump(x,v))/s)))[4],1e3*np.sqrt(C[4,4])
def two(os):
    def band(a,c):
        s=n_=e=0; F=[]
        for o in os:
            f,y,n,b=np.array(P[o]).T; q=(f>=a)&(f<c); s+=(y[q]*n[q]).sum(); n_+=n[q].sum(); e+=((y[q].mean()+b[0])**2*n[q]).sum(); F+=[np.log(f[q]).mean()]
        return np.mean(F),s/n_,np.sqrt(e)/n_
    (a,A,ea),(m,M,em),(c,C,ec)=band(.105,.14),band(.165,.205),band(.25,.36); t=(m-a)/(c-a); r=M/np.exp((1-t)*np.log(A)+t*np.log(C)); return r,r*np.sqrt((em/M)**2+((1-t)*ea/A)**2+(t*ec/C)**2)
S=[v for v in V if v[0] in P]; known,later=S[:1],S[1:]
print('\n2. IS THERE A BEAT AT %.2f? Ruler one: size in thousandths of the light squared. Ruler two: 1 means none.'%BEAT); R=[]
for v in S:
    a,e=one(v[0]); r,er=two([v[0]]); R.append((a,e,r,er)); print('  %-15s %-8s light %s  ruler one %5.1f (%.1f)  ruler two %.2f (%.2f)%s'%(v[0],day(v[1]),v[3],a,e,r,er,'   <- known answer, the beat is there' if v in known else ''))
q=np.array(R[1:]); w=1/q[:,1]**2; a=(w*q[:,0]).sum()/w.sum(); r,er=two([v[0] for v in later]); w2=1/q[:,3]**2
print('  The %d later visits, %s to %s, together: ruler one %.1f (%.1f), ruler two %.2f (%.2f). One by one, ruler two runs from %.2f to %.2f.'%(len(later),day(later[0][1]),day(later[-1][1]),a,1/np.sqrt(w.sum()),r,er,q[:,2].min(),q[:,2].max()))
print('  Together, ruler one weighs each visit by its error, and ruler two adds up all their readings.')
print('  The best beat 8.8\'s own search finds in each later visit. None is seen well (12 or more):')
for v in later: print('    %-8s %s, better by %s'%(day(v[1]),v[4],v[7]))

print('\n3. THE USA SATELLITE, arXiv:astro-ph/0006234, table 1, page 4'); U=[r[1:] for r in rows if r[0]=='usa']
for u in U: print('  %s to %s: %s (%s)'%tuple(u[:4]))
print('  %d readings, %s at the start of the list and %s at the end.'%(len(U),U[0][2],U[-1][2]))
print('\n4. THE BEPPOSAX SATELLITE, arXiv:astro-ph/0304261, table 5, page 22')
for r in rows:
    if r[0]=='beppo': print('  %-14s %-10s thousand volts: %s%s, size %s, %s'%(r[1],r[2],r[3],'' if r[4]=='none' else ' (+%s, -%s)'%(r[4],r[5]),r[6],r[7]))
print('  Page 10, on the June drop: "unexpectedly it again decreases, going back to the April 12 value".')
