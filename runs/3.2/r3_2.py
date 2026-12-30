# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""3.2 recounted, second check, 30 Dec 2026: how many of Manacitra's fez readout errors (Zenodo 24404529) fall inside our nearest hourly check's 99.9% range. Exact (Clopper-Pearson) ranges; our counts taken as 1,000 shots a state, which gives back the range printed in check_m/last_ride/s4/outside.txt for marrakesh q52."""
import sys,os; sys.path.insert(0,os.path.expanduser('~/repo/checks/reads_claims_code'))
import numpy as np, datetime as dt, wo_data as W; from scipy.stats import beta
def cp(p,n,a=.001): x=np.round(p*n); return np.where(x>0,beta.ppf(a/2,x,n-x+1),0),np.where(x<n,beta.ppf(1-a/2,x+1,n-x),1)
print(__doc__); print('check of the ruler: 12 in 1,000 gives %.4f to %.4f (printed there: 0.0037 to 0.0280)'%tuple(float(v) for v in cp(np.array([.012]),1000)))if False else print('check of the ruler: 12 in 1,000 gives',[round(float(v[0]),4) for v in cp(np.array([.012]),1000)],'(printed there: 0.0037, 0.028)')
m=W.manacitra(); N=1000; print('whole counts at 1,000 shots:',bool(np.allclose(m['ours_p10']*N,np.round(m['ours_p10']*N),atol=1e-3)),'| their shots a state',m['n'],'| ours less theirs %.1f minutes'%(m['lag_h']*60)); tot=ins=0
for k,l in(('p10','reads 1 when 0'),('p01','reads 0 when 1')):
    o,t=m['ours_'+k],m['theirs_'+k]; g=np.isfinite(o)&np.isfinite(t); lo,hi=cp(o[g],N); i=(t[g]>=lo)&(t[g]<=hi); q=np.where(g)[0]; tot+=g.sum(); ins+=i.sum(); print('%s: %d of %d inside | outside: %s'%(l,i.sum(),g.sum(),[('q%d'%a,round(float(t[a]),4),round(float(o[a]),4)) for a in q[~i]]))
print('together %d of %d'%(ins,tot))
