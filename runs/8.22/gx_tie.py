# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""GX 339-4, 28 March 2010: DOES THE LIGHT, DOUBLED, KEEP STEP WITH THE X-RAYS, two for one, in the light that was held until 30 Dec? Prospecting, defined after F608, F613, F619 (infrared, same day) were read.
OURS: each step stacks on the last, so the light's slow step squared (.04 to .12 a second) follows the X-ray's step at double (.08 to .24).
SEATS: infrared (telescope on the ground), visible V 1, V 2 and ultraviolet U 1, U 1b, U 4, U 5 (camera on the X-ray spacecraft). One night, one hole; stretches are separate times.
MEASURE: tie = sum of light-step^2 x conj(X-ray step), steps only (each divided by its own size), over half-seconds good in both. Length 0 to 1, and an angle.
NULL 1, SLID TIME: the same pair slid by 100 s or more, every 7 s. Score = (length - slid mean)/slid spread; share = slides as long or longer.
NULL 2, X-RAY ECHO: the X-ray's own slow step squared is taken off the X-ray's double step first (one complex number, fitted). What's left must still follow the light if the light carries its own part.
NULL 3, LIGHT ECHO: light-step^2 against the light's own double step; an ordinary lopsided wave in the light shows here.
LIFT, the bent answer's mark, by lift_try's recipe: light loudness against X-ray level, both below .03, light level taken off both; slid the same way. A bend lifts, ours doesn't.
Beside each: slow step against slow step, one for one."""
import numpy as np,os,sys
D=os.path.expanduser('~/work/second check/gx339/data/'); DT=.5
def fill(x,ok): x=x/x[ok].mean()-1; return np.interp(np.arange(len(x)),np.where(ok)[0],x[ok])
def band(x,lo,hi):
    n=len(x); f=np.fft.fftfreq(n,DT); w=1/(1+np.exp(-(f-lo)/.004))/(1+np.exp((f-hi)/.004)); w[f<=0]=0; return 2*np.fft.ifft(np.fft.fft(x)*w)
def low(x,hi=.03): f=np.abs(np.fft.fftfreq(len(x),DT)); return np.fft.ifft(np.fft.fft(x)*(f<hi)).real
def one(x): return x/np.maximum(np.abs(x),1e-12)
def tie(p,q,m): return (p[m]*np.conj(q[m])).mean()
def slides(p,q,mp,mq,stat):
    n=len(p); return np.array([stat(p,np.roll(q,s),mp&np.roll(mq,s)) for s in range(int(100/DT),n-int(100/DT),14)])
def lift(L,X,mL,mX):
    m=mL&mX; a=low(np.abs(band(L,.04,.12))**2); b=low(X); c=low(L); g=lambda v:v[m]-np.polyval(np.polyfit(c[m],v[m],1),c[m]); return np.corrcoef(g(a),g(b))[0,1]
def read(L,X,mL,mX):
    L,X=fill(L,mL),fill(X,mX); m=mL&mX; o={}; l=band(L,.04,.12); x=band(X,.04,.12); l2,x2=band(L,.08,.24),band(X,.08,.24)
    def sc(p,q,ma,mb):
        t=tie(p,q,ma&mb); s=np.abs(slides(p,q,ma,mb,tie)); return abs(t),np.degrees(np.angle(t)),(abs(t)-s.mean())/s.std(),(1+(s>=abs(t)).sum())/(1+len(s))
    o['two for one']=sc(one(l)**2,one(x2),mL,mX); k=tie(x**2,x2,mX).conj()/(np.abs(x[mX])**4).mean(); r=x2-k*x**2; o['after X-ray echo']=sc(one(l)**2,one(r),mL,mX); o['X-ray echo alone']=sc(one(x)**2,one(x2),mX,mX); o['light echo alone']=sc(one(l)**2,one(l2),mL,mL); o['one for one']=sc(one(l),one(x),mL,mX)
    v=lift(L,X,mL,mX); s=np.array([lift(L,np.roll(X,q),mL,np.roll(mX,q)) for q in range(200,len(L)-200,42)]); o['lift']=(v,0,(v-s.mean())/s.std(),(1+(s>=v).sum())/(1+len(s))); return o,m.sum()*DT
def sets():
    z=np.load(D+'ir_half_seconds.npz'); yield 'infrared',z['ir'].astype(float),z['x'].astype(float),z['okl'],z['okx']; yield 'faint star (check)',z['faint'].astype(float),z['x'].astype(float),z['okl'],z['okx']
    g=np.load(D+'gx_half_seconds.npz')
    for k in('V1','V2','U1','U1b','U4','U5'): yield k,g[k+'_light']-float(g[k+'_sky'])*0,g[k+'_x'],g[k+'_okl'],g[k+'_okx']
if __name__=='__main__':
    print(__doc__); R={}
    for nm,L,X,a,b in sets():
        L,X=np.where(a,np.nan_to_num(L),0),np.where(b,np.nan_to_num(X),0); o,sec=read(L,X,a.copy(),b.copy()); R[nm]=o; print(f'\n{nm}: {sec:.0f} s good in both')
        for k,(t,an,s,p) in o.items(): print(f'   {k:<18} {t:+.3f}  angle {an:+5.0f}  score {s:+6.2f}  slid as big {p:.3f}')
    np.save('gx_tie.npy',R,allow_pickle=True); print('\nLOOKS: 8 rows x 6 measures = 48')
