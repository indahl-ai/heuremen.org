# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""What separates the dark-patch neighbors that turn beside a nearly matching lit tone from those that don't? Every reading in, three processors, 27 layouts (20 have such a reading). 2 January 2027, after seeing the data.
For each reading: patch of ten dark, at least one lit qubit within 10 MHz. The partner is the fewest-links one of those; ties go to the closer tone. Turned = past 1 degree a pulse and three errors, eight pulses. Kept = signal after eight pulses over signal after the equal wait.
Each feature is scored by names, not readings: how often a turned name has a bigger value than one that never turned (0.5 = no help), with shuffled names for chance. Kingston is read with fez's tones."""
import contextlib,io,json,os,collections,numpy as np
from tallies_1_18 import *
P={}
for c in('fez','kingston','marrakesh'):
    d=json.load(open(os.path.expanduser('~/repo/arxiv_one_readout/control_run/backend_properties_ibm_%s.json'%c))); P[c]=[{x['name']:x['value'] for x in q} for q in d['qubits']]
F=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'qubit_freq.json')))
fq=lambda c,q:1000*F[c][q] if c in F else float('nan')
def xy(q): r,k=divmod(q,20); return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
def load():
    R=[]
    for c,nm,Z,M,S,E,w,Ns in layouts():
        o=signal(Z,M,len(S),lambda m:w(m,8)); a,e=turn(o); (p,n),(d,_)=o['M'],o['D']
        for i,q in enumerate(S):
            if any(home(x)==home(q) for x in E): continue
            C=[(HOPS[q][x],abs(tone(c,x)-tone(c,q)),x) for x in E if abs(tone(c,x)-tone(c,q))<10]
            if not C: continue
            h,g,x=min(C); k=abs(p[i])/max(abs(d[i]),1e-4); ke=np.sqrt(1+k*k)/max(abs(d[i]),1e-4)/np.sqrt(n); (a1,b1),(a2,b2)=xy(q),xy(x)
            R.append(dict(c=c,lay=nm,q=q,x=x,links=h,gap=g,many=len(C),turn=-a[i]/8,e=e[i]/8,kept=k,ke=ke,faint=abs(d[i])<.1,row=b1==b2,across=abs(a1-a2),down=abs(b1-b2),right=a2-a1,below=b2-b1,col=a1,higher=tone(c,x)-tone(c,q),df=fq(c,x)-fq(c,q),adf=abs(fq(c,x)-fq(c,q)),f=fq(c,q),fx=fq(c,x),q_to_tone=tone(c,q)-fq(c,q),T1=P[c][q].get('T1',float('nan')),T2=P[c][q].get('T2',float('nan')),err=P[c][q].get('readout_error',float('nan')),lit=len(E),wait=abs(d[i]),between=q%20>=16))
    for x in R: x['up']=abs(x['turn'])>1 and abs(x['turn'])>3*x['e']; x['lost']=1-x['kept']>3*x['ke']
    return R
def auc(a,b): a,b=np.array(a,float),np.array(b,float); a,b=a[np.isfinite(a)],b[np.isfinite(b)]; return ((a[:,None]>b).mean()+.5*(a[:,None]==b).mean()) if len(a) and len(b) else np.nan
def score(V,key,names=True,n=4000):
    g=collections.defaultdict(list); [g[x['c'],x['q']].append(x) for x in V]; v=np.array([np.median([float(y[key]) for y in Y if np.isfinite(float(y[key]))] or [np.nan]) for Y in g.values()]); u=np.array([any(y['up'] for y in Y) for Y in g.values()]); ok=np.isfinite(v); v,u=v[ok],u[ok]; s=auc(v[u],v[~u]); r=np.random.default_rng(1); z=[auc(v[p],v[~p]) for p in (r.permutation(u) for _ in range(n))]; return s,np.mean(abs(np.array(z)-.5)>=abs(s-.5)-1e-12),np.median(v[u]),np.median(v[~u]),int(u.sum()),int((~u).sum())
if __name__=='__main__':
    print(__doc__); R=load(); f=lambda V:'%d of %d turned, %d lost signal, %d names'%(sum(x['up'] for x in V),len(V),sum(x['lost'] for x in V),len({(x['c'],x['q']) for x in V})); print('all:',f(R),'| layouts',len({(x['c'],x['lay']) for x in R}))
    print('\nby place of the partner')
    for h in sorted({x['links'] for x in R}): print('  %d links: %s'%(h,f([x for x in R if x['links']==h])))
    for r in(True,False): print('  same row' if r else '  other row',f([x for x in R if x['row']==r]))
    A=[x for x in R if x['row'] and x['across']==4]; print('  next along the row (four columns):',f(A)); print('  six links or fewer, not next along the row:',f([x for x in R if x['links']<=6 and not(x['row'] and x['across']==4)]))
    print('\nwithin "next along the row", by feature: names that ever turned against names that never did')
    K=('gap','higher','right','col','down','adf','df','f','fx','q_to_tone','T1','T2','err','many','lit','between','wait','kept')
    for nm,V in(('next along the row',A),('all 1,002',R)):
        print(' ',nm)
        for k in K: s=score(V,k); print('    %-10s turned middle %8.3f, not %8.3f | score %.2f, chance %.3f | names %d and %d'%(k,s[2],s[3],s[0],s[1],s[4],s[5]))
    print('\nnext along the row, gap and turned, by processor')
    for c in P:
        for lo,hi in((0,1),(1,2),(2,3),(3,5),(5,10)): print('  ',c,'%d to %d MHz:'%(lo,hi),f([x for x in A if x['c']==c and lo<=x['gap']<hi]))
    print('\nevery name next along the row, every reading')
    for x in sorted(A,key=lambda x:(x['c'],x['gap'],x['q'])): print('  %s %s q%d by q%d | %s%s | gap %.1f, lit tone %s | partner to the %s, row %d col %d | qubit %.0f MHz, partner %+.0f | turn %.1f (%.1f) | kept %.2f (%.2f)%s'%(x['c'],x['lay'],x['q'],x['x'],'TURNED ' if x['up'] else '',('LOST' if x['lost'] else ''),x['gap'],'higher' if x['higher']>0 else 'lower','right' if x['right']>0 else 'left',x['q']//20,x['col'],x['f'],x['df'],x['turn'],x['e'],x['kept'],x['ke'],' FAINT' if x['faint'] else ''))
    print('\nturned, partner anywhere else'); [print('  %s %s q%d by q%d, %d links, gap %.1f | turn %.1f (%.1f) | kept %.2f (%.2f)'%(x['c'],x['lay'],x['q'],x['x'],x['links'],x['gap'],x['turn'],x['e'],x['kept'],x['ke'])) for x in R if x['up'] and x not in A]
