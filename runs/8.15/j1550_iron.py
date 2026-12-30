# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,json,io,contextlib
import numpy as np
sys.path.insert(0,'~/work/check_l/light3/iron')
with contextlib.redirect_stdout(io.StringIO()): import j1550_read as J
E=np.linspace(2,20,721); h=E>=7.1; r=np.geomspace(1,1000,400); KEV=1.602e-9
def knock(T,G,K,dfl):
    sh=np.array([np.trapezoid(r*e**2/np.expm1(np.minimum(e/(T*r**-.75),600)),r) for e in E]); sh*=dfl*1e-7/(np.trapezoid(sh*E,E)*KEV); p=K*E**-G
    return np.trapezoid(p[h],E[h]),np.trapezoid(sh[h],E[h]),np.trapezoid(p*E,E)*KEV/1e-7
rows=[]
for q in J.rows:
    c=J.cols(J.A[q['n']]);
    if 'W' not in q: rows.append(q); continue
    v=[J.num(z[1]) for z in c]; T,R,G,K,ed,tau=v[:6]; q.update(T=T,R=R,G=G,K=K,edge=ed,eu=c[4][2],edn=c[4][3],tau=tau,tu=c[5][2],td=c[5][3])
    q['Kp'],q['Kd'],q['plchk']=knock(T,G,K,q['disk']); q['Hp']=q['Kp']+q['Kd']; rows.append(q)
if __name__=='__main__':
    f=lambda v,n=2:'-' if v is None else ('%.'+str(n)+'f')%v
    print('n mjd | X | hard part of X | raw N +/- | share eV +/- | E line | per knock N/Hp (+ limit) | disk part of the knocks | edge keV | bite')
    for q in rows:
        if 'W' not in q: print(q['n'],q['mjd'],f(q.get('flux'),3),'no line fit printed'); continue
        print(q['n'],'%.2f'%q['mjd'],'|',f(q.get('flux'),3),'|',f(q.get('pl'),3),'| %.2f +%s %s | %.0f +%s %s | %s | %.2f (to %.2f) | %.0f%% | %.2f | %.2f'%(q['N'],q['Nu'],q['Nd'],q['W'],q['Wu'],q['Wd'],'6.5 set' if q['fixed'] else '%.2f'%q['E'],q['N']/q['Hp'],(q['N']+q['Nu'])/q['Hp'],100*q['Kd']/q['Hp'],q['edge'],q['tau']))
    k=[q['plchk']/q['pl'] for q in rows if 'W' in q and q.get('pl') and q['pl']>.01]; print('check, my power-law 2-20 amount over the printed one: %.2f to %.2f, middle %.2f'%(min(k),max(k),np.median(k)))
    P=[('CLIMB 1, start to the big peak',1,16),('FALL 1',17,72),('CLIMB 2, up to the plateau',73,105),('NO IRON LIGHT, X-ray high',106,117),('PLATEAU, on and off',118,145),('HARD LIGHT BACK',146,162),('FALL 2',163,184),('FAINT END',185,207)]
    print('\nPHASE | spectra | with iron light over 2 errors | zero | raw N range | share range | N per knock: middle (low to high) | edge range | bite range')
    for n,a,b in P:
        g=[q for q in rows if a<=q['n']<=b and 'W' in q]; s=[q for q in g if q['Nd'] and q['N']>2*abs(q['Nd'])]; y=[q['N']/q['Hp'] for q in g]
        print('%s | %d | %d | %d | %.2f to %.2f | %.0f to %.0f | %.2f (%.2f to %.2f) | %.2f to %.2f | %.2f to %.2f'%(n,len(g),len(s),sum(q['N']==0 for q in g),min(q['N'] for q in g),max(q['N'] for q in g),min(q['W'] for q in g),max(q['W'] for q in g),np.median(y),min(y),max(y),min(q['edge'] for q in g),max(q['edge'] for q in g),min(q['tau'] for q in g),max(q['tau'] for q in g)))
    y0=np.median([q['N']/q['Hp'] for q in rows if q['n']<=15]); print('\nIF IRON HAD KEPT SHINING as it did per knock on climb 1 (%.2f), expected against the printed top of the bar:'%y0)
    for q in rows:
        if 'W' in q and q['N']==0 and q['n']<185: print(q['n'],'%.2f expected %.2f, seen 0.00 to %.2f, bite at %.2f keV %.2f deep (+%s %s)'%(q['mjd'],y0*q['Hp'],q['Nu'],q['edge'],q['tau'],q['tu'],q['td']))

    print('\nONLY THE OUTSIDE HARD LIGHT (power law) AS KNOCKS, disk left out. Climb 1 gives:'); y1=np.median([q['N']/q['Kp'] for q in rows if q['n']<=15]); print('%.2f per knock'%y1)
    a=b=0
    for q in rows:
        if 'W' in q and 73<=q['n']<=145:
            e=y1*q['Kp']; t=q['N']+(q['Nu'] or 0); lo=q['N']-abs(q['Nd'] or 0); w='UNDER' if t<e else 'OVER' if lo>e else 'fits'
            print(q['n'],'%.2f X %.3f hard %.3f expected %.2f seen %.2f (%.2f to %.2f) %s'%(q['mjd'],q['flux'],q['pl'],e,q['N'],lo,t,w))
    for n,a,b in P:
        g=[q for q in rows if a<=q['n']<=b and 'W' in q]; y=[q['N']/q['Kp'] for q in g]; w=[('u' if q['N']+(q['Nu'] or 0)<y1*q['Kp'] else 'o' if q['N']-abs(q['Nd'] or 0)>y1*q['Kp'] else 'f') for q in g]
        print('%s: middle %.2f; under %d, fits %d, over %d of %d'%(n,np.median(y),w.count('u'),w.count('f'),w.count('o'),len(g)))
