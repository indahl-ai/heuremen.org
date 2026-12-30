# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,json,io,contextlib,numpy as np
os.environ['HELD']='0'; sys.path.insert(0,'~/work/check_c/last_ride/logic/sweep'); sys.dont_write_bytecode=True; import analyze as A
R='~/repo/arxiv_one_readout/reach_run'; T={}
for chip in('ibm_fez','ibm_kingston','ibm_marrakesh'):
    J=A.Job('reach',chip,R); I=J.info; sh=J.rec['shots']; h={84,86,144}|({13,15,111,113,115,119} if 'marr' in chip else set())
    for k,l in enumerate(I['layouts']):
        z={}
        for m in 'DM': x,y=[J.mean_pm((0,1),'fin',len(l['S']),layout=k,mode=m,N=I['N'],setting=s) for s in('XX','YY')]; z[m]=(np.arctan2(y,x),np.hypot(x,y))
        t=np.degrees(A.wrap(z['M'][0]-z['D'][0])); e=np.degrees(np.sqrt(1/z['M'][1]**2+1/z['D'][1]**2)/np.sqrt(2*sh)); al=np.minimum(z['D'][1],z['M'][1])>=5/np.sqrt(2*sh)
        for q,d,a,b,o in zip(l['S'],l['d'],t,e,al): T.setdefault(chip,[]).append((q,l['centre'],d,a/8,abs(a)/b,o,q in h))
for nm,f in(('four links',lambda d:d==4),('seven or more',lambda d:d>=7)):
    for lab,g in(('everyone',lambda r:True),('left out',lambda r:not r[6])):
        x=[r for c in T for r in T[c] if f(r[2]) and g(r)]; y=[r for r in x if r[5]]; print(nm,lab,'past three errors: %d of %d readable, %d of %d with all in'%(sum(r[4]>3 for r in y),len(y),sum(r[4]>3 for r in x),len(x)))
    for c in T: print('   left-out ones,',c[4:],', '.join('q%d (from q%d, %d links) %+.2f deg a pulse, %.1f errors%s'%(r[0],r[1],r[2],r[3],r[4],'' if r[5] else ', too faint') for r in T[c] if f(r[2]) and r[6]) or 'none')
