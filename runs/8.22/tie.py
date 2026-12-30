# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys,os; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.expanduser('~/repo/papers/findings/disco_holes'))
import numpy as np, gx_two_lights as W
CH=[('steps only',{}),('.05 to .11',dict(lo=.05,hi=.11)),('.03 to .13',dict(lo=.03,hi=.13)),('.06 to .10',dict(lo=.06,hi=.10)),('loud beats',dict(loud=True)),('X echo off',dict(echo=True)),('loud, echo off',dict(loud=True,echo=True))]
def runs(f): z=np.load(f); return {k[:-6]:(np.where(z[k[:-6]+'_okl'],z[k],0),np.where(z[k[:-6]+'_okx'],z[k[:-6]+'_x'],0),z[k[:-6]+'_okl'].copy(),z[k[:-6]+'_okx'].copy()) for k in z.files if k.endswith('_light')}
def table(S,**kw): return {k:W.tab(*W.steps(*v,**kw),v[2],v[3]) for k,v in S.items()}
if __name__=='__main__':
    for f in sys.argv[1:]:
        S=runs(f); print('\n'+f)
        for nm,kw in CH:
            T=table(S,**kw); a=[W.join(list(T.values()),seed=s) for s in(1,2)]; print('  %-14s size %.4f angle %+6.1f chance %.5f, seed 2 %.5f | '%(nm,*a[0],a[1][2])+' '.join('%s %.3f %+.0f'%(k,abs(t[0]),np.degrees(np.angle(t[0]))) for k,t in T.items()))
