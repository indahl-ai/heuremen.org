# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Do the particle stretches in visits 124, 127 and 186 touch finding 8.23? Asked by the second reader's count, 30 Dec 2026, after the data. Color and brightness made three ways: the table 8.23 used, raw counts with everything in, raw counts with stretches of high 12 to 15 keV rate out (the second reader's cut). Then the same foretelling, one visit out and the four."""
import glob
s=open('four.py').read().split("f=np.array([o in FOUR")[0]; exec(s.replace("os.path.abspath(__file__)","os.path.abspath('four.py')")); f=np.array([o in FOUR for o in O]); V={}
for o in O:
    z=np.load(f'j1820/c/{o}.npz'); N=len(z['c_soft']); g=z['gti']; T=float(z['t0'])+.125*(np.arange(N)+.5); j=np.searchsorted(g[:,0],T,'right')-1; ok=(j>=0)&(T<g[np.maximum(j,0),1]); m=N//128; on=np.interp(T,z['mt'],z['on'])
    r=lambda k:(z[k][:m*128]*ok[:m*128]).reshape(m,128).sum(1).astype(float); L=(on*ok)[:m*128].reshape(m,128).sum(1)*.125; u=L>0; b=r('c_l1215')[u]/L[u]; q=b<=max(.004,1.5*np.percentile(b,25)); S,A=r('c_soft')[u],r('c_hard')[u]; V[o]=[(A[k].sum()/S[k].sum(),(A[k]+S[k]).sum()/L[u][k].sum()) for k in(np.ones(len(q),bool),q)]
c0,x0=c.copy(),x.copy(); print(__doc__)
for nm,cc,xx in(('the table 8.23 used',c0,x0),('raw, everything in',np.array([V[o][0][0] for o in O]),np.log10([V[o][0][1] for o in O])),('raw, particle stretches out',np.array([V[o][1][0] for o in O]),np.log10([V[o][1][1] for o in O]))):
    c,x=cc,xx; w=[]
    for st in('color','light','days'):
        d=np.array([(y[i]-told(np.arange(n)==i,st))[0] if 0 else float(y[i]-told(np.arange(n)==i,st)[0]) for i in range(n)]); w.append(f'{st} x{10**np.sqrt((d**2).mean()):.2f}, four x{10**np.sqrt(((y[f]-told(f,st))**2).mean()):.2f}')
    print(f'{nm:<30}',' | '.join(w))
