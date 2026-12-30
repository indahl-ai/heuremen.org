# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,numpy as np; from multiprocessing import get_context
from scipy.optimize import minimize
q=np.load('flare.npz'); en=np.load('energy.npy'); d=np.minimum(q['idx'],8); keV=en[d,0]*q['ch']+en[d,1]; T0=.63+2.75
def photons_(dets=range(9),lo=25,hi=100,cut=None):
    m=(q['idx']<9)&np.isin(q['idx'],list(dets))&(keV>=lo)&(keV<hi); return np.sort(q['t'][m]-T0)
N=2048; NB=8; P=7.563; K=6; F=92.7; a=0.; SPAN=(10,370); E=[(18,23),(24,27),(28,31),(32,38)]; nm='RHESSI'
def load(x):
    global on,slow,W,ph,turn
    c=np.histogram(x,SPAN[0]+np.arange((SPAN[1]-SPAN[0])*N+1)/N)[0].astype(float); on=[(float(SPAN[0]),c)]
    g=np.arange(-400,401)/N; g=np.exp(-g**2/2/.03**2); g/=g.sum(); slow=[np.convolve(np.pad(c,400,'reflect'),g,'valid')]
    W=[(0,j) for j in range(0,len(c)-N+1,N//4)]; mid=np.array([SPAN[0]+(j+N/2)/N for _,j in W]); ph=((mid/P%1)*NB).astype(int); turn=(mid//P).astype(int)
def specs(C):
    Y=np.fft.rfft(np.stack([C[i][j:j+N] for i,j in W]),axis=1); n=np.maximum(Y[:,0].real,1); p=2*np.abs(Y)**2/n[:,None]; return p/p[:,300:600].mean()*2
load(photons_()); rng=np.random.default_rng(1)
s_=open('~/work/check_c/ring/c7_pitch.py').read(); s_=s_[s_.index("F0=F;"):s_.index("if __name__=='__main__':")]; exec(s_)
f=np.arange(int(F)-5,int(F)+7)
def seatbox(T):
    o=[]
    for x,y in E:
        m=(ph==K)&(turn>=x)&(turn<=y); e=T[m].mean(0); fl=np.r_[e[f[0]-20:f[0]],e[f[-1]+1:f[-1]+21]].mean(); w=np.maximum(e[f]-fl*1.15,0); o.append((w*f).sum()/w.sum() if w.sum()>0 else np.nan)
    return np.array(o)
side=np.r_[66:87,100:121]
def bump(T,E=E,K=K,ex=()):
    o=[]
    for x,y in E:
        m=(ph==K)&(turn>=x)&(turn<=y)&~np.isin(turn,ex); e=T[m].mean(0); c=np.polyfit(side,e[side],1); r=e/np.polyval(c,np.arange(len(e)))-1; b=np.array([r[k-1:k+2].mean() for k in range(88,99)])*np.sqrt(3*m.sum()/2.75); o.append((b.max(),88+int(b.argmax()),b[92-88:95-88].max()))
    return np.array(o)
def rate(E=E,K=K):
    n=np.array([on[0][1][j:j+N].sum() for _,j in W]); return np.array([n[(ph==K)&(turn>=x)&(turn<=y)].mean() for x,y in E])
def noring(i): rg=np.random.default_rng([5,i]); return bump(specs([rg.poisson(np.maximum(r,0)).astype(float) for r in slow]))
