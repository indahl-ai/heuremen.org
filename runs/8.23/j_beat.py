# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""MAXI J1820+070, NICER 2018, hard visits before MJD 58303. A second reader, written separately from climbs.py, 30 Dec 2026.
Usage: python3 j_beat.py 128 l210 (then 64 and 256). DATA is the folder of nicer_*.npz light curves; set J1820_DATA to point at yours.
Beat = the frequency with half the flicker's power under it, 2 to 10 keV, photon noise taken off, from 1/SEG to 4 a second.
Which of days, X-ray color, 4 to 9 keV brightness foretells ln(beat) best, for visits it has not seen."""
import numpy as np,glob,os,sys
C=os.path.join(os.environ.get('J1820_DATA','c'),''); DT=.125; FOUR=('105','107','127','131')
def visit(f,seg=128.,key='l210',need=.9):
    z=np.load(f); n=len(z['c_soft']); t0=float(z['t0']); g=z['gti']; live=np.zeros(n+2)
    for a,b in (g-t0)/DT:
        a,b=max(a,0),min(b,n)
        if b<=a: continue
        i,j=int(a),int(b)
        if i==j: live[i]+=b-a
        else: live[i]+=i+1-a; live[i+1:j]+=1; live[j]+=b-j
    live=np.clip(live[:n],0,1); ok=live>.999; T=t0+DT*np.arange(n); on=np.interp(T,z['mt'],z['on']) if len(z['mt']) else np.full(n,52.); ok&=on>0
    c={k:z['c_'+k].astype(float) for k in('l122','l24','soft','hard','l210','l1215')}; m=int(seg/DT); f_=np.fft.rfftfreq(m,DT)[1:]; P=[]; R=[]; i=0; w=np.where(ok)[0]
    if len(w)==0: return None
    i=w[0]
    while i+m<=n:
        o=ok[i:i+m]
        if o.mean()<need or not o[0]:
            q=np.where(ok[i+1:])[0]
            if len(q)==0: break
            i+=1+q[0]; continue
        k=np.arange(m); x=np.interp(k,k[o],(c[key][i:i+m]/on[i:i+m])[o]); mu=x.mean(); cr=c[key][i:i+m][o].mean()/DT; P.append(2*DT/m*abs(np.fft.rfft(x/mu-1)[1:])**2/o.mean()-2/cr*1.); R.append(cr); i+=m
    s={k:(c[k][ok]).sum()/(on[ok].sum()*DT) for k in c}; mjd=float(z['ref'])+T[ok].mean()/86400
    return mjd,s,f_,np.array(P),ok.sum()*DT
def half(f,p,hi=4.):
    u=f<=hi; q=np.cumsum(p[u]); q/=q[-1]; j=np.argmax(q>=.5); a=q[j-1] if j else 0.; lo=f[0]-f[0] if j==0 else f[j-1]; return lo+(f[j]-lo)*(.5-a)/(q[j]-a)
def table(seg=128.,key='l210',need=.9):
    o=[];
    for f in sorted(glob.glob(C+'*.npz')):
        v=visit(f,seg,key,need); i=os.path.basename(f)[7:10]
        if v is None: o.append((i,np.nan)); continue
        mjd,s,fr,P,sec=v; b=e=np.nan
        if len(P):
            b=half(fr,P.mean(0)); r=np.random.default_rng(1);
            if len(P)>2: e=np.std([np.log(max(half(fr,P[r.integers(0,len(P),len(P))].mean(0)),1e-4)) for _ in range(100)])
        o.append((i,mjd,b,e,len(P),sec,s['soft']+s['hard'],s['hard']/s['soft'],(s['soft']+s['hard'])/s['l122'],(s['soft']+s['hard'])/s['l24'],P.mean(0).sum()*fr[0] if len(P) else np.nan))
    return o
if __name__=='__main__':
    seg=float(sys.argv[1]); key=sys.argv[2]; T=table(seg,key); np.save('j_%d_%s.npy'%(seg,key),np.array([t if len(t)>2 else (t[0],)+(np.nan,)*10 for t in T],dtype=object),allow_pickle=True)
    if seg==128 and key=='l210':
        print(__doc__); print('visit  day      beat/s  err(ln) pieces good s | 4-9 keV per detector | 6-9/4-6 | 4-9/.5-2 | 4-9/2-4 | flicker power')
        for t in T: print('%s %s'%(t[0],'%.2f  %.4f  %.3f  %3d %6.0f | %.3f | %.4f | %.4f | %.4f | %.4f'%t[1:] if len(t)>2 else 'nothing'))
