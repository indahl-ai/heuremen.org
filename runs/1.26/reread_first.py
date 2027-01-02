# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,inspect,numpy as np
sys.dont_write_bytecode=True; P=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,P)
import first_count as F
mode,out=sys.argv[1],sys.argv[2:]
if mode=='near':
    s=inspect.getsource(F.turns); k='    n=len(us);T=np.zeros((n,2,6))'; assert s.count(k)==1
    ins="""    kk=EN; best=None
    i_=lambda t:np.minimum((t//10).astype(int),2); r_=np.arange(len(us))
    def tr(w):
        nu=0; de=0
        for j,N in enumerate(EN):
            t=N*us; i=i_(t); f=t/10-i; b=w[r_,i]*(1-f)+w[r_,i+1]*f; raw=deg(pc[:,j])-b; pr=N*nu/de if de else 0*b; v=pr+wrap(raw-pr); nu=nu+N*v; de+=N*N
        return nu/de
    M=(0,1,-1,2,-2,3,-3); al=np.array([tr(wp+m*360*np.arange(4)[None]) for m in M]); ch=np.array(M)[np.abs(al).argmin(0)]; print('   readings moved to another circle:',int((ch!=0).sum()),'of',len(us)); wp=wp+360*ch[:,None]*np.arange(4)[None]
"""
    exec(compile(s.replace(k,ins+k),'patched','exec'),F.__dict__)
sys.argv=['x',P+'/first_count_arrows.npz']+out
src=open(P+'/first_count_by_size.py').read().replace('from first_count import *','import first_count as F_; globals().update({k:v for k,v in vars(F_).items() if not k.startswith("__")})')
exec(compile(src,P+'/first_count_by_size.py','exec'),{'__name__':'__main__','__file__':P+'/first_count_by_size.py'})
