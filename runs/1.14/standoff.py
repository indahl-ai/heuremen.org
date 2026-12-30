# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import re,sys,os,numpy as np
t=open('~/repo/DISCO/holes/TONE_POWER_RESULT.md').read(); rows=[]
for l in t.split('\n'):
    m=re.match(r'\s*(q\d+) (\S+) \| ((?:[+-][\d.]+ ){4}[+-][\d.]+), ([\d.]+) \| (.*?) \| ((?:[\d.]+ ){4}[\d.]+), ([\d.]+) \| .*? \| (\d+), ([\d.]+) \|',l)
    if m: rows.append((m[1],[float(x) for x in m[3].split()],float(m[4]),[float(x) for x in m[6].split()],float(m[7]),int(m[8]),float(m[9])))
stuck={'q58','q76','q94','q103','q85','q67','q46'}
print('A rows read',len(rows),'by steps',{s:sum(r[5]==s for r in rows) for s in sorted({r[5] for r in rows})},'| jumpers shown apart:',sorted(stuck))
for keep,lab in ((lambda r:True,'every name'),(lambda r:r[0] not in stuck,'jumpers out')):
    print(' ',lab)
    for s in (1,2,3,4,5):
        g=[r for r in rows if (r[5]==s if s<5 else r[5]>=5) and keep(r)]
        if not g: continue
        T=np.array([r[1] for r in g]); e=np.array([r[2] for r in g]); L=np.array([r[3] for r in g])
        q=(np.abs(T[:,:2])<2*e[:,None]).all(1); sw=(np.abs(T[:,2:4])>3*e[:,None]).any(1)
        print(f'   steps {s}{"+" if s==5 else ""} n{len(g):3d} | middle size {np.round(np.median(abs(T),0),1)} | middle signed {np.round(np.median(T,0),1)} | down {(T<0).sum(0)} | error {np.median(e):.1f} | quiet at .03 and .06: {q.sum()}, of those swing by .25: {(q&sw).sum()} | arrow kept {np.round(np.median(L,0),2)}')
print('  quiet at first, next door, name by name (.03 .06 .12 .25 .5, arrow at .5):')
for r in rows:
    if r[5]==1 and max(abs(r[1][0]),abs(r[1][1]))<2*r[2]: print('    ',r[0],r[1],'error',r[2],'kept',r[3])
sys.path.insert(0,'~/repo/checks/reads_seat/light_dose'); os.chdir(sys.path[0]); sys.dont_write_bytecode=True
from contextlib import redirect_stdout; import io
with redirect_stdout(io.StringIO()): import dose as X
K,AA,H,dist=X.K,X.AA,X.H,X.dist; x=K-K.mean()
d=np.array([np.degrees(np.angle(H[a]/H[0.0])) for a in AA]); st=np.abs((np.diff(d,axis=1)+180)%360-180); ok=(np.min([np.abs(H[a]).min(0) for a in H],0)>.12)&(st.max((0,1))<90)
D=np.degrees(np.unwrap(np.radians(d),axis=1)); T=(x[None,:,None]*D).sum(1)/(x**2).sum()
print('\nB lookTri2, tones',AA,'pulse counts',list(K),'seats',len(ok),'readable',ok.sum())
for lab,w in (('readable',ok),('the rest',~ok)):
    for s in (1,2,3):
        g=w&(dist==s)
        if g.any(): v=T[:,g]; print(f'   {lab} steps {s} n{g.sum():3d} | middle size a pulse {np.round(np.median(abs(v),1),2)} | signed {np.round(np.median(v,1),2)} | down {(v<0).sum(1)} | grows every step {(np.diff(abs(v),axis=0)>0).all(0).sum()}')
