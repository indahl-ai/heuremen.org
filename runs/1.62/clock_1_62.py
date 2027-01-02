# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.62, kingston q131: is the change under pulses only a pulse that lasts longer or shorter than the wait set against it? 2 January 2027, after seeing the data.
A. The link itself, from plain waits with the pulsed qubits in 1 and in 0. Runs 1201 to 1203 hold waits of 2.176, 4.352, 7.36, 8.704 and 17.728 microseconds. They are not all multiples of one pulse, so whole circles can be counted. One frequency and one starting angle, searched from -3,000 to 3,000 kHz.
B. The same search under pulses: 1, 2 and 4 pulses back to back, and 2 and 4 pulses with 3.008 microseconds of dark between them. The dark between pulses must turn at the rate of A, so what is left is the turn in one pulse.
C. Every wired neighbor as a clock: 1 less 0 per pulse length, lit over dark, with its error."""
from link_1_62 import *
DARK=[('D0%d','D1%d',n,2.176*n) for n in(1,2,4)]+[('E0%d','E1%d',2,7.36),('E0%d','E1%d',4,17.728)]
LIT=[('K%d','S1%d',n,0) for n in(1,2,4)]+[('G0%d','G1%d',2,3.008),('G0%d','G1%d',4,9.024)]; F=np.arange(-6000,6001)*.5; w180=lambda v:(v+180)%360-180
def get(a,i,arms):
    S,E=a[2],a[3]; o=[]
    for d,u,n,t in arms: x,y=S[u%n][i],S[d%n][i]; o.append((n,t,np.angle(x*np.conj(y)),np.hypot(E[u%n][i]/abs(x),E[d%n][i]/abs(y))))
    return np.array(o).T
def link(rows):
    ""
    s=0;W=0
    for n,t,p,e in rows: w=1/np.maximum(e,.05)**2; s=s+abs((w[:,None]*np.exp(1j*(p[:,None]-2*np.pi*1e-3*np.outer(t,F)))).sum(0)); W+=w.sum()
    return s/W
if __name__=='__main__':
    print(__doc__); rs=(1201,1202,1203); A=[angles('kingston',r) for r in rs]; q=A[0][0]; i=q.index(131)
    D=[get(a,i,DARK) for a in A]; L=[get(a,i,LIT) for a in A]
    print('\nA. q131, waits only');
    for r,d in zip(rs,D): print('  run',r,'waits',d[1].round(3).tolist(),'angle 1 less 0',np.degrees(d[2]).round().tolist(),'error',np.degrees(d[3]).round(1).tolist())
    def peaks(s,k=6):
        o=[];z=s.copy()
        for _ in range(k): j=z.argmax(); o.append((float(F[j]),round(float(s[j]),4))); z[abs(F-F[j])<20]=0
        return o
    sA=link(D); print('  all three runs, best frequencies in kHz and how well they line up (1 is perfect):',peaks(sA,8))
    for r,d in zip(rs,D): print('  run',r,'alone:',peaks(link([d]),5))
    for f in(-996.5,996.5): j=abs(F-f)<25; print('  nearest to IBM\'s %.1f kHz: best %.1f lines up %.4f'%(f,F[j][sA[j].argmax()],sA[j].max()))
    print('\nB. q131, pulses')
    for r,d in zip(rs,L): print('  run',r,'pulses',d[0].astype(int).tolist(),'dark between',d[1].tolist(),'angle 1 less 0',np.degrees(d[2]).round().tolist(),'error',np.degrees(d[3]).round(1).tolist())
    R=np.radians(np.arange(-360,360)/2)
    def lit(rows,f):
        s=0;W=0
        for n,t,p,e in rows: w=1/np.maximum(e,.05)**2; s=s+abs((w[:,None]*np.exp(1j*(p[:,None]-2*np.pi*1e-3*(t*f)[:,None]-np.outer(n,R)))).sum(0)); W+=w.sum()
        return s/W
    M=np.array([lit(L,f) for f in F]); free=M.max(1); print('  dark between pulses, its own best frequencies:',peaks(free,8))
    for f,_ in peaks(sA,4):
        s=lit(L,f); j=s.argmax(); per=w180(360*f*2.176e-3); g=np.degrees(R[j]); ch=w180(g-per); print('  if the link is %.1f kHz: one wait %.1f, one pulse %.1f, change %.1f, lines up %.4f | as time alone: %s microseconds'%(f,per,g,ch,s[j],[round(float((ch+360*k)/(360*f*1e-3)),3) for k in(-1,0,1)]))
    print('\nC. every wired neighbor as a clock, all six runs')
    B=[angles('kingston',r) for r in RUNS['kingston']]; pulsed=set().union(*[a[1] for a in B]); ks=[[n for n in(1,2,3,4,6,9) if 'D0%d'%n in a[2]] for a in B]; rows=[]
    for n in q:
        if n in pulsed or not NB[n]&pulsed: continue
        i=q.index(n); d=[fit(a[2],a[3],i,'D1','D0',k) for a,k in zip(B,ks)]; l=[fit(a[2],a[3],i,'S1','K',k) for a,k in zip(B,ks)]; wa=lambda X:(sum(x[0]/x[3]**2 for x in X)/sum(1/x[3]**2 for x in X),1/np.sqrt(sum(1/x[3]**2 for x in X))); (a_,ea),(b_,eb)=wa(d),wa(l); rows.append((n,a_,ea,b_,eb,min(a[4][i] for a in B)))
    def slope(X):
        x,y,ex,ey=(np.array([r[j] for r in X]) for j in(1,3,2,4)); g=np.arange(.3,2,.0005); c=((y[:,None]-g*x[:,None])**2/(ey[:,None]**2+(g*ex[:,None])**2)).sum(0); k=c.argmin(); s=max(1,c[k]/(len(X)-1)); ok=g[c<c[k]+s]; return g[k],(ok[-1]-ok[0])/2,c[k],len(X)
    for r in sorted(rows,key=lambda r:-abs(r[1])): print('  q%-4d wait %7.2f (%.2f)  pulse %7.2f (%.2f)  %s separation %.1f'%(r[0],r[1],r[2],r[3],r[4],'ratio %.2f (%.2f)'%(r[3]/r[1],abs(r[3]/r[1])*np.hypot(r[2]/r[1],r[4]/r[3])) if abs(r[1])>4*r[2] else 'too small to be a clock',r[5]))
    Y=[r for r in rows if r[0]!=131]; print('  all but q131, one ratio: %.3f (error %.3f), misfit %.0f on %d'%slope(Y)); Z=[r for r in Y if r[5]>=3 and abs(r[1])<15]; print('  readable and under 15: %.3f (error %.3f), misfit %.0f on %d'%slope(Z))
    for drop in(102,46): print('  the same without q%d: %.3f (error %.3f), misfit %.0f on %d'%((drop,)+slope([r for r in Z if r[0]!=drop])))
