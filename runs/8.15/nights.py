# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys,io,contextlib,re
import numpy as np
def rk(a):
    a=np.array(a,float); return np.array([(a<v).sum()+((a==v).sum()-1)/2 for v in a])
def spearmanr(a,b): return (np.corrcoef(rk(a),rk(b))[0,1],)
sys.path.insert(0,'~/work/check_l/light3/iron')
with contextlib.redirect_stdout(io.StringIO()): import j1550_iron as I
J=I.J; H=J.table(range(31,34)); R={q['n']:q for q in I.rows}
def hx(k):
    m=[(x,t) for i,(x,t) in enumerate(H[k]['mid']) if x>300 and i==len(H[k]['mid'])-1]
    return m[-1][1] if m and m[-1][1]!='---' else 'none printed'
def chi(k):
    c=[t for x,t in J.A[k]['mid'] if '(' in t and 'f' not in t]; return c[-1] if c else '-'
print('n | MJD | raw iron | smallest line it could show, 1 err: raw, eV | line keV | bite keV depth | power law X | disk X | knocks | 20-100 keV | fit (points)')
for k in range(97,151):
    q=R[k]; z='%.2f'%q['N'] if q['N']-abs(q['Nd'])>0 and q['N']>0 else ('%.2f, bar touches 0'%q['N'] if q['N'] else 'ZERO')
    print(k,'|','%.2f'%q['mjd'],'|',z,'| %.2f, %.0f'%(q['Nu'],q['Wu']),'|','set' if q['fixed'] else '%.2f'%q['E'],'| %.2f %.2f'%(q['edge'],q['tau']),'| %.3f | %.3f | %.3f |'%(q['pl'],q['disk'],q['Kp']),hx(k),'|',chi(k))
S=[R[k] for k in range(73,150)]
print('\nWHAT TRAVELS WITH RAW IRON, spectra 73-149 (rank match, -1 to 1):')
for nm,f in (('power-law knocks over 7.1',lambda q:q['Kp']),('power-law 2-20 X-ray',lambda q:q['pl']),('disk X-ray',lambda q:q['disk']),('bite depth',lambda q:q['tau']),('bite energy',lambda q:q['edge']),('disk heat',lambda q:q['T'])): print('  %-28s all %.2f | 97-149 only %.2f'%(nm,spearmanr([q['N'] for q in S],[f(q) for q in S])[0],spearmanr([q['N'] for q in S[24:]],[f(q) for q in S[24:]])[0]))
hi=[q for q in R.values() if 'E' in q and not q['fixed'] and q['E']-abs(q['Ed'] or 0)>6.97]; print('\nLines whose whole bar sits above 6.97, the bluest main iron line:',[(q['n'],q['E'],-q['Ed'],q['edge']) for q in hi])
z=[q for q in S if q['N']==0]; w=[q for q in S if q['N']>0 and q['mjd']>51163]; print('bite energy, zero nights: middle %.2f; line nights from 51163: %.2f'%(np.median([q['edge'] for q in z]),np.median([q['edge'] for q in w])))

det=[k for k in range(73,150) if hx(k)[0].isdigit()]; print('\n20-100 keV SEEN on:',[(k,hx(k),R[k]['N']) for k in det])
lim=[k for k in range(97,150) if not hx(k)[0].isdigit()]; print('not seen or not printed, 97-149: %d, raw iron from %.2f to %.2f; zero on %d'%(len(lim),min(R[k]['N'] for k in lim),max(R[k]['N'] for k in lim),sum(R[k]['N']==0 for k in lim)))
print('163a, printed beside 163b and dropped by my reader: 51254.092, line 6.82, raw 1.51 +.38 -.40, share 76, bite 8.75 (.89)')
