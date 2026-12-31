# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""How well days, color and brightness each foretell the beat. Second reader, 30 Dec 2026. Reads the j_*.npy tables that j_beat.py makes; ln(beat) throughout.
Score: typical miss (root mean square of ln(true/foretold)), read as percent, and share of the scatter explained out of sample (1 - miss^2/miss of the plain mean^2).
Rules of foretelling: line, cubic, and a local line over the nearest 30% of visits. No visit is left out but those with no beat."""
import numpy as np,sys
from j_beat import C,DT
FOUR=('105','107','127','131')
def clean_table():
    ""
    o={}; import glob,os
    for f in sorted(glob.glob(C+'*.npz')):
        z=np.load(f); i=os.path.basename(f)[7:10]; n=len(z['c_soft']); g=z['gti']; T=float(z['t0'])+DT*(np.arange(n)+.5); j=np.searchsorted(g[:,0],T,'right')-1; ok=(j>=0)&(T<g[np.maximum(j,0),1]); on=np.interp(T,z['mt'],z['on']); m=n//128; r=lambda k:(z[k][:m*128]*ok[:m*128]).reshape(m,128).sum(1).astype(float); L=(on*ok)[:m*128].reshape(m,128).sum(1)*DT; u=L>0; b=r('c_l1215')[u]/L[u]; q=b<=max(.004,1.5*np.percentile(b,25))
        s={k:r('c_'+k)[u][q].sum()/L[u][q].sum() for k in('l122','l24','soft','hard')}; o[i]=(s['soft']+s['hard'],s['hard']/s['soft'],(s['soft']+s['hard'])/s['l122'],(s['soft']+s['hard'])/s['l24'],b.mean(),q.mean())
    return o
def fore(x,y,xn,how):
    mu,sd=x.mean(),x.std(); u=(x-mu)/sd; v=(xn-mu)/sd
    if how=='line': return np.polyval(np.polyfit(u,y,1),v)
    if how=='cubic': return np.polyval(np.polyfit(u,y,3),v)
    o=[]; k=max(8,int(.3*len(u)))
    for a in np.atleast_1d(v): d=abs(u-a); h=np.sort(d)[k-1]*1.0001+1e-9; w=np.clip(1-(d/h)**3,0,1)**3; A=np.c_[np.ones_like(u),u-a]; o.append(np.linalg.lstsq(A*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0][0])
    return np.array(o)
def out(x,y,t,how,gap):
    p=np.zeros_like(y)
    if gap==0:
        for i in range(len(y)): k=np.arange(len(y))!=i; p[i]=fore(x[k],y[k],x[i:i+1],how)[0]
    else:
        b=((t-t.min())//gap).astype(int)
        for q in np.unique(b): p[b==q]=fore(x[b!=q],y[b!=q],x[b==q],how)
    return p
def mean_out(y,t,gap):
    b=np.arange(len(y)) if gap==0 else ((t-t.min())//gap).astype(int); return np.array([y[b!=b[i]].mean() for i in range(len(y))])
def report(lab,V,y,t,ids):
    print('\n##',lab,'| visits',len(y)); blk=((t-t.min())//10).astype(int); ub=np.unique(blk)
    for gap in(0,10):
        b0=y-mean_out(y,t,gap); print(' %s out | plain mean misses by %.3f'%('one visit' if gap==0 else 'ten days',np.sqrt((b0**2).mean())))
        for how in('line','cubic','local'):
            R={n:y-out(x,y,t,how,gap) for n,x in V.items()}
            print('   %-6s'%how+' | '.join('%s miss %.3f (middle %.3f) R2 %+.3f'%(n,np.sqrt((r**2).mean()),np.median(abs(r)),1-(r**2).sum()/(b0**2).sum()) for n,r in R.items()))
            if how!='local' or True:
                nm=list(V);
                for a,b in((nm[0],nm[1]),(nm[2],nm[1])):
                    s=[]
                    for seed in(1,2):
                        rng=np.random.default_rng(seed); q=[]
                        for _ in range(2000): k=np.concatenate([np.where(blk==j)[0] for j in rng.choice(ub,len(ub))]); q.append(np.sqrt((R[a][k]**2).mean())-np.sqrt((R[b][k]**2).mean()))
                        s.append('[%+.3f, %+.3f]'%tuple(np.percentile(q,(2.5,97.5))))
                    print('          %s miss minus %s miss, ten-day blocks redrawn, 95%%: seed 1 %s, seed 2 %s'%(a,b,*s))
if __name__=='__main__':
    print(__doc__); cl=clean_table(); print('12-15 keV rate per detector, share of time kept, by visit, where under .9 kept:',' '.join('%s:%.3f/%.2f'%(i,v[4],v[5]) for i,v in cl.items() if v[5]<.9))
    for f in('j_128_l210.npy','j_64_l210.npy','j_256_l210.npy'):
        T=np.load(f,allow_pickle=True); ids=T[:,0].astype(str); X=T[:,1:].astype(float); k=(X[:,0]<58303)&(X[:,1]>0); ids=ids[k]; X=X[k]; t,y=X[:,0],np.log(X[:,1]); c=np.array([cl[i] for i in ids]); print('\n=================',f,'no beat, so out:',[a for a,b in zip(T[:,0],T[:,2]) if not b>0])
        V0={'days':t,'color 4-9/.5-2':np.log(X[:,7]),'brightness':np.log(X[:,5])}

        V0['6-9/4-6']=np.log(X[:,6]); V0['4-9/2-4']=np.log(X[:,8])
        V1={'days':t,'color 4-9/.5-2':np.log(c[:,2]),'brightness':np.log(c[:,0]),'6-9/4-6':np.log(c[:,1]),'4-9/2-4':np.log(c[:,3])}
        report('everything in',V0,y,t,ids)
        if '128' in f:
            report('particle-bright 16 s stretches out of color and brightness',V1,y,t,ids); e=np.arange(len(y))[t>58197]; report('particle-bright out, and from 21 March on (rise left out, shown beside)',{a:b[e] for a,b in V1.items()},y[e],t[e],ids[e])
        four=np.isin(ids,FOUR); print('\nTHE FOUR, foretold from the other %d:'%(~four).sum())
        for lab,V in(('everything in',V0),('particle-bright out',V1)):
            for how in('line','cubic','local'):
                print('  %s, %s'%(lab,how));
                for n,x in V.items(): p=fore(x[~four],y[~four],x[four],how); r=y[four]-p; print('    %-15s '%n+' | '.join('%s true %.3f told %.3f'%(i,np.exp(a),np.exp(b)) for i,a,b in zip(ids[four],y[four],p))+' | miss %.3f'%np.sqrt((r**2).mean()))
