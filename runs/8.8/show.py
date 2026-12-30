# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,json; D=os.path.expanduser('~/work/second check/climbs/')
def load(SET): os.environ['SET']=SET; sys.argv=['x','none']; d={'__file__':D+'climbs.py','__name__':'x'}; exec(compile(open(D+'climbs.py').read(),'climbs.py','exec'),d); return d
def two(np,x,y,e,dn):
    A=np.stack([np.ones(len(x)),x-x.mean(),dn],1); s=.08
    for _ in range(12): w=1/(e**2+s**2); C=np.linalg.inv(A.T@(A*w[:,None])); b=C@(A.T@(w*y)); r=y-A@b; s=np.sqrt(max((w*(r**2-e**2)).sum()/w.sum(),1e-4))
    return b[2],np.sqrt(C[2,2]*len(x)/max(len(x)-3,1)),b[1]
for SET in('_nicer',''):
    C=load(SET); np=C['np']; G=C['P']['GR']; m={}; NM=('all the power','in my band','lower hump')
    for o in C['OB']: L,M=int(C['META'][o][0]),int(C['META'][o][1]); m[o]=C['beats'](G[L].bin(C['Z']['P_'+o]),M,L,1)
    json.dump({o:[*map(float,v[0]),float(v[1])] for o,v in m.items()},open(D+'beats%s.json'%SET,'w'))
    for c in C['CL']:
        R=[r for r in C['PK'] if r['climb']==c]; print('\n## %s: %d pointings on file, %d timed'%(c,len(R),sum(r['pointing'] in m for r in R)))
        for r in R:
            o=r['pointing']
            if o in m: b,cl=m[o]; print('  %-5s %-15s %.2f light %9.4f color %s | beat %7.4f a second (x/ %.2f) | band %.4f, lower hump %.4f%s'%(r['part'],o,float(r['mjd']),float(r['l49'] or 'nan'),r['color'],10**b[0],10**(1.96*b[1]),10**b[2],10**b[4],' | faint flicker' if cl<25 else ''))
            else: print('  %-5s %-15s %.2f light %s color %s | not timed: %s'%(r['part'],o,float(r['mjd']),r['l49'],r['color'],r['state']))
        g={p:[r for r in R if r['part']==p and r['pointing'] in m and float(r['l49'] or 0)>0] for p in('up','down')}
        for j,n in enumerate(NM):
            t=[]
            for p in('up','down'):
                v=g[p]
                if len(v)>=3: Y=np.array([m[r['pointing']][0] for r in v]); b,s,e=C['line'](C['X'](v),Y[:,2*j],Y[:,2*j+1]); t.append('%s %d rows, light x%.1f: beat goes as light^%.2f +- %.2f, own scatter %.2f'%(p,len(v),10**np.ptp(C['X'](v)),b,1.96*e,s))
                else: t.append('%s %d rows'%(p,len(v)))
            if len(g['down'])>=2 and len(g['up'])>=2:
                xu,xd=C['X'](g['up']),C['X'](g['down']); lo,hi=max(xu.min(),xd.min())-.03,min(xu.max(),xd.max())+.03; v=[(x,m[r['pointing']][0],k) for k,(xs,rs) in enumerate(((xu,g['up']),(xd,g['down']))) for x,r in zip(xs,rs) if lo<=x<=hi]; nu=sum(k==0 for *_,k in v); nd=len(v)-nu
                if nu>=2 and nd>=2: d,e,_=two(np,np.array([a[0] for a in v]),np.array([a[1][2*j] for a in v]),np.array([a[1][2*j+1] for a in v]),np.array([float(a[2]) for a in v])); t.append('SAME BRIGHTNESS (%d up, %d down): the beat coming down is x%.2f of going up [%.2f, %.2f]'%(nu,nd,10**d,10**(d-1.96*e),10**(d+1.96*e)))
                else: t.append('same brightness: %d up, %d down, too few'%(nu,nd))
            print('  == %-13s '%n+' | '.join(t))
