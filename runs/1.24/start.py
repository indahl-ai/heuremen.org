# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,io,json,contextlib,numpy as np
P=os.path.expanduser('~/repo/heuremen.org/runs/1.24/turns.py'); s=open(P).read(); H=os.path.expanduser('~/work/check_m/last_ride/h03/turns.py')
row="    for a,b_ in x.items(): tot"; s=open(H).read(); assert s.count(row)==1
s=s.replace(row,"    G[c]=dict(S=np.array(S),k=k,d=d,e=e,land=land.copy(),load=load,t=t)\n"+row); G={}; sys.argv=[H,'all']
wr=lambda x:(x+180)%360-180; out={}
s=s.replace("print('ALL THREE","START=None\nprint('ALL THREE")
B=os.path.dirname(H)+'/data/'
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s,H,'exec'),{'__name__':'x','__file__':H,'G':G})
R=[]
for c in G:
    for day,(jf,rf) in enumerate((('control_run/job_ibm_%s.json','control_run/raw_ibm_%s.npz'),('flipcheck_run2/flipjob_ibm_%s.json','flipcheck_run2/flipraw_ibm_%s.npz'))):
        J=json.load(open(B+jf%c)); z=np.load(B+rf%c); S=J['S']; M=J['meta']; v=[]
        if day:
            C=[np.concatenate([z['c_%d'%i] for i,m in enumerate(M) if m['arm']=='CAL' and m['state']==q])[:,S] for q in '01']; m0,m1=C[0].mean(0),C[1].mean(0); u=m1-m0; one=lambda x:np.real((x-m0)*np.conj(u))/abs(u)**2>.5; p0,p1=one(C[0]).mean(0),one(C[1]).mean(0)
        for st in ('XX','YY'):
            a=np.concatenate([z['fin_%d'%i] for i,m in enumerate(M) if (m['arm'],m.get('mode'),m.get('N'),m.get('setting'))==('S','D',0,st)])
            if day: x=(1-2*one(a if a.shape[1]==len(S) else a[:,S])).mean(0); x=(x-(1-p0-p1))/(p1-p0)
            else: x=np.array([(1-2*((a[:,a.shape[1]-1-k//8]>>(k%8))&1).astype(int)).mean() for k in range(len(S))])
            v.append(x)
        Z=v[0]+1j*v[1]; out[c,day]=(np.abs(Z),np.degrees(np.angle(Z)))
    g=G[c]; mid=[np.median(out[c,i][1]) for i in (0,1)]
    print('%s middle start: day one %.1f deg size %.2f, day two %.1f deg size %.2f'%(c,mid[0],np.median(out[c,0][0]),mid[1],np.median(out[c,1][0])))
    for i,q in enumerate(g['S']): R.append((c,int(q),bool(g['land'][i]),g['d'][i],g['e'][i],out[c,0][0][i],wr(out[c,0][1][i]-mid[0]),out[c,1][0][i],wr(out[c,1][1][i]-mid[1]),8*g['k'][i]))
print('neighbors',len(R),'land',sum(r[2] for r in R))
for A,L in ((10,.85),(20,.8),(30,.7)):
    b=[abs(r[6])>A or r[5]<L for r in R]; b2=[abs(r[8])>A or r[7]<L for r in R]; e=[x or y for x,y in zip(b,b2)]
    f=lambda w:'%d of %d land'%(sum(r[2] for r,x in zip(R,w) if x),sum(w))
    print('off by >%d deg or size <%.2f | day one off start: %s | day two off start: %s | either: %s | neither: %s'%(A,L,f(b),f(b2),f(e),f([not x for x in e])))
print('every neighbor off start by the middle choice:')
for r in R:
    if abs(r[6])>20 or r[5]<.8 or abs(r[8])>20 or r[7]<.8: print('  %s q%d day one size %.2f off %+.0f | day two size %.2f off %+.0f | next-day miss %+.0f (error %.1f) %s'%(r[0],r[1],r[5],r[6],r[7],r[8],r[3],r[4],'LANDS' if r[2] else 'MISSES'))
print('the ten biggest misses in errors:')
for r in sorted(R,key=lambda r:-abs(r[3])/r[4])[:10]: print('  %s q%d miss %+.0f = %.1f errors | day one start size %.2f off %+.0f | day two size %.2f off %+.0f'%(r[0],r[1],r[3],abs(r[3])/r[4],r[5],r[6],r[7],r[8]))
