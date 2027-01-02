# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""The patch tallies, counted again straight from the shots. Written new on 2 January 2027; no code shared with check1.py, model3.py or last.py. Defined after seeing the data.
Turn a pulse = angle of the lit arm less the angle of an equal wait, same job. Eight pulses, over 8. Where a layout also has 2 and 4 pulses, all three are fitted at once on the full circle (errors and 2 degrees in quadrature).
Turned = past 1 degree and past three errors. Patch of eight = four columns by two rows. Patch of ten = plus the qubit that joins its two rows, plus the one that hangs below it. Kingston is read with fez's tones."""
import json,os,io,zipfile,collections,numpy as np
ZP=zipfile.ZipFile(os.path.expanduser('~/repo/heuremen.org/runs/raw/reach_run.zip')); X='work/seat/patch/exp/'; text=lambda p:json.loads(ZP.read(p)); data=lambda p:dict(np.load(io.BytesIO(ZP.read(p))))
T=json.load(open(os.path.expanduser('~/repo/papers/findings/patch_match/tones.json')))
tone=lambda c,q:1000*T['fez' if c=='kingston' else c][str(q)]

link=collections.defaultdict(set)
def tie(a,b): link[a].add(b); link[b].add(a)
for r in range(8):
    for k in range(15): tie(20*r+k,20*r+k+1)
    if r<7:
        for j in range(4): u=(3 if r%2==0 else 1)+4*j; tie(20*r+16+j,20*r+u); tie(20*r+16+j,20*r+20+u)
def home(q):
    ""
    return (q%20//4,q//40) if q%20<16 else ((q%20-16),q//40)
JOIN=[q for q in range(156) if q%20>=16 and (q//20)%2==0]; TWELVE=[q for q in range(156) if q%20>=16 and (q//20)%2==1]
def hops(a):
    d={a:0}; f=[a]
    for x in f:
        for y in link[x]:
            if y not in d: d[y]=d[x]+1; f.append(y)
    return d
HOPS=[hops(a) for a in range(156)]
def signal(Z,M,n,want):
    ""
    o={}
    for arm in 'MD':
        v=[]
        for st in('XX','YY'):
            ones=np.zeros(n); shots=0
            for i,m in enumerate(M):
                if m['mode']==arm and m['setting']==st and want(m):
                    a=Z['fin_%d'%i]; shots+=len(a)
                    for q in range(n): ones[q]+=((a[:,a.shape[1]-1-q//8]>>(q%8))&1).sum()
            v.append(1-2*ones/shots)
        o[arm]=(v[0]+1j*v[1],shots)
    return o
def turn(o):
    (p,a),(d,b)=o['M'],o['D']; return np.degrees(np.angle(p/d)),np.degrees(np.sqrt(1/(a*abs(p).clip(1e-4)**2)+1/(b*abs(d).clip(1e-4)**2)))
G=np.arange(-9000,9000)/100
def layouts():
    for c in('fez','kingston','marrakesh'):
        D=X+'2026-10-22-reach-run/'; j=text(D+'job_reach_ibm_%s.json'%c); Z=data(D+'raw_reach_ibm_%s.npz'%c)
        assert {tuple(sorted(e)) for e in j['info']['coupling_edges']}=={tuple(sorted((a,b))) for a in link for b in link[a]},'drawing and file differ'
        for i,l in enumerate(j['info']['layouts']): yield c,'reach%d'%l['centre'],Z,j['meta'],l['S'],l['E'],lambda m,N,i=i:m['layout']==i and m['N']==N,(8,)
        D=X+'2026-10-22-deciding-runs/'; j=text(D+'job_distance_ibm_%s.json'%c); Z=data(D+'raw_distance_ibm_%s.npz'%c)
        for l in('ball','spread'): yield c,l,Z,j['meta'],j['info']['S_'+l],j['info']['E_'+l],lambda m,N,l=l:m['layout']==l and m['N']==N,(8,)
        for nm,d in(('control','2026-10-21-control-run/'),)+((('dose','2026-10-22-dose-repeat/'),) if c=='fez' else ()):
            j=text(X+d+'job_ibm_%s.json'%c); Z=data(X+d+'raw_ibm_%s.npz'%c)
            for k,arm,E in((39,'S',j['E']),(10,'C',j['K10']),(1,'C',j['K1'])): yield c,nm+str(k),Z,j['meta'],j['S'],E,lambda m,N,arm=arm,k=k:m['arm']==arm and m['K']==k and m['N']==N,(2,4,8) if k==39 else (8,)
def rows():
    R=[]
    for c,nm,Z,M,S,E,w,Ns in layouts():
        A={N:turn(signal(Z,M,len(S),lambda m:w(m,N))) for N in Ns}; a,e=A[8]; t8=a/8; e8=e/8; tf,ef=t8,e8
        if len(Ns)>1: tf=G[sum(((A[N][0][:,None]-N*G[None]+180)%360-180)**2/(A[N][1][:,None]**2+4) for N in Ns).argmin(1)]
        for i,q in enumerate(S): R.append(dict(c=c,lay=nm,q=q,E=E,t8=float(t8[i]),e=float(e8[i]),t=float(tf[i]),many=len(Ns)>1,ten=any(home(x)==home(q) for x in E),eight=any(home(x)==home(q) and x not in TWELVE for x in E),near=min((abs(tone(c,x)-tone(c,q)),x) for x in E)))
    return R
if __name__=='__main__':
    print(__doc__); R=rows(); print(len(R),'readings,',len({(x['c'],x['lay']) for x in R}),'layouts')
    for key,nm in(('t8','eight pulses alone'),('t','full circle where 2 and 4 pulses exist')):
        up=lambda x,lim=1:abs(x[key])>lim and abs(x[key])>3*x['e']; f=lambda V,lim=1:'%d of %d'%(sum(up(x,lim) for x in V),len(V)); print('\n== '+nm)
        J=[x for x in R if x['q'] in JOIN]; print('joining qubits, patch of eight lit: %s | dark: %s'%(f([x for x in J if x['eight']]),f([x for x in J if not x['eight']])),[(x['c'],x['lay'],'q%d'%x['q'],round(x[key],1),round(x['e'],1)) for x in J if not x['eight'] and up(x)]); print('  with the one below counted in the patch: lit %s | dark %s'%(f([x for x in J if x['ten']]),f([x for x in J if not x['ten']])))
        D=[x for x in R if not x['ten']]; print('patch of ten dark: %s | lit: %s'%(f(D),f([x for x in R if x['ten']]))); n=[x for x in D if x['near'][0]<10]; print('  a lit tone within 10 MHz anywhere: %s (so %d did not turn) | none that close: %s'%(f(n),sum(not up(x) for x in n),f([x for x in D if x['near'][0]>=10]))); print('  by name:',[(x['c'],x['lay'],'q%d'%x['q'],round(x[key],1),round(x['e'],1),'q%d %.1f MHz %d links'%(x['near'][1],x['near'][0],HOPS[x['q']][x['near'][1]])) for x in D if up(x)])
        V=[x for x in R if x['q'] in TWELVE]; ab=lambda x:any(home(y)==home(x['q']) for y in x['E']); be=lambda x:any(y%20<16 and (y%20//4,y//40)==(x['q']%20-16,x['q']//40+1) or (y in JOIN and home(y)==(x['q']%20-16,x['q']//40+1)) for y in x['E'])
        for a in(1,0):
            for b in(1,0): print('  the 12: above %s below %s: %s'%(('dark','lit')[a],('dark','lit')[b],f([x for x in V if ab(x)==bool(a) and be(x)==bool(b)])))

    def eightpatch(q): return None if q in TWELVE else home(q)
    print('\n== 1.64 row_partner, turned = 3 degrees and three errors, six layouts a processor')
    for key in('t8','t'):
        V=[x for x in R if x['lay'][:5]=='reach' or x['lay'][:7]=='control']; o=collections.Counter()
        for x in V:
            q=x['q']; E=set(x['E']); k=q%20; step=4 if k<16 else 1; rp=[p for p in((q-step,q+step)) if 0<=p<156 and p//20==q//20 and (p%20<16)==(k<16)]
            own=None if eightpatch(q) is None else any(eightpatch(p)==eightpatch(q) for p in E); z=(own,any(p in E for p in rp)); o[z,'n']+=1; o[z,'up']+=abs(x[key])>=3 and abs(x[key])>3*x['e']
        print('  ',key,{'own patch %s, row partner %s'%(a,b):'%d of %d'%(o[(a,b),'up'],o[(a,b),'n']) for a in(True,False,None) for b in(True,False)})
    print('\n== kingston q75 in these layouts'); [print('  ',x['lay'],'patch lit' if x['ten'] else 'patch dark','turn %.1f (%.1f)'%(x['t'],x['e']),'closest lit tone q%d, %.1f MHz, %d links'%(x['near'][1],x['near'][0],HOPS[75][x['near'][1]])) for x in R if x['c']=='kingston' and x['q']==75]
