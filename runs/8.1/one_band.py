# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, numpy as np
p=sys.argv[1]; sys.argv=['x','none']
t=open(p).read(); i=t.rfind("if __name__"); N={'__file__':p,'__name__':'x'}; exec(compile(t if i<0 else t[:i],p,'exec'),N)
L=N['L']; LEG=N['LEG']; J=N['J13']; band=N['BIG'][J]; key=(J,'our days'); F=L['D']['j1348']()[0]; W=__import__('json').load(open(N['SET']))
full=LEG[J]['radio'].copy(); d=LEG[J]; other=[m for m in LEG if m.startswith('MAXI J1348') and m!=J]; keepo={m:LEG[m]['radio'].copy() for m in other}
print('window start %.1f, return %.1f, end %.1f'%(d['down'][0]-12,d['down'][0],d['down'][1]))
k=(full[0]>=d['down'][0]-12)&(full[0]<=d['down'][1])
for a,b,e,l,f in F.T[k]: print('  MJD %.3f (day %+.1f) %.3f mJy%s %.1f GHz'%(a,a-d['down'][0],b,' LIMIT' if l else '',f))
u=(full[0]>=d['up'][0])&(full[0]<=d['up'][1])
print('rise readings by GHz:',sorted(F[4][u]))
def run(name,sel):
    d['radio']=full[:,sel]
    for m in other: LEG[m]['radio']=keepo[m][:,sel]
    try:
        g=np.random.default_rng(46); v,me=L['rise'](J,band); nl=(v[3]==me).sum(); ab=L['line'](v,me,g,1500); rt,ry,re=L['fall'](J); R=N['book'](key,rt,ry,ab,g,re)
        print(name,'| rise pairs %d (this rise %d) | fall %d'%(v.shape[1],nl,len(rt)),'|',' | '.join('%s %.2f [%.2f, %.2f]'%(n_,*N['wide'](N['q3'](R[i]),W.get('|'.join((J,'our days',n_)),1.))) for i,n_ in N['DAYS'].items() if i in (4,7)))
    except Exception as x: print(name,'could not run:',type(x).__name__,x)
run('as filed, all bands',np.ones(F.shape[1],bool)); run('1.3 GHz only',F[4]<2); run('5 GHz and up only',F[4]>4)
