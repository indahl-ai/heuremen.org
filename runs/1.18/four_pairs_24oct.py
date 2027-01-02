# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Two checks on the four far pairs. 2 January 2027, defined after seeing the data.
1: how many links away the near-tone qubit was. 2: fez, 24 October, q0 to q19 pulsed and q22 and q32 dark: each neighbor's turn a pulse against one over the gap squared, added over every pulsed qubit in its patch. One scale: the middle of the other neighbors, leaving out q28, q30, q34 and the neighbor itself.
python3 four_pairs_24oct.py tones.json reach_run.zip after_light_out.txt, with gap_power.py beside it. Needs numpy."""
import sys
src=open(__file__.replace('four_pairs_24oct.py','gap_power.py')).read(); AFTER=sys.argv[3]; sys.argv=sys.argv[:3]; DOC=__doc__
exec(src[:src.index('\nG=np.arange')].split('"""',2)[2]); print(DOC)
import re
def hop(a):
    d={a:0}; Q=[a]
    for u in Q:
        for v in nb[u]:
            if v not in d: d[v]=d[u]+1; Q.append(v)
    return d
for q,m in ((28,32),(30,22),(34,70),(19,59)):
    h=hop(q); v=[min(h[x] for x,_ in r['near']) for r in R if r['q']==q and not r['own'] and r['near']]
    print('q%d: partner q%d is %d links away | the %d own-patch-dark readings had their nearest close tone at links'%(q,m,h[m],len(v)),sorted(v))
t={int(k):1000*v for k,v in T['fez'].items()}
rate={int(a):float(b) for a,b in re.findall(r'(?m)^  q(\d+)\s+(-?[\d.]+) \|',open(AFTER).read())}
LIT=range(20); X={}
print('\nfez, 24 October, q0 to q19 pulsed, q22 and q32 dark. turn a pulse = my rate x 1.66 us')
for q in rate: X[q]=sum((100/abs(t[q]-t[m]))**2 for m in LIT if patch(m)==patch(q) and m!=q)
for q in sorted(rate):
    if not X[q]: print('  q%d %.2f | nothing pulsed in its patch'%(q,1.66*rate[q])); continue
    sc=[1.66*rate[n]/X[n] for n in rate if n not in (q,28,30,34) and X[n]]
    L=[(m,round(abs(t[q]-t[m]))) for m in LIT if patch(m)==patch(q)]
    print('  q%d %.2f | formula sum %.2f, scale from the others %.2f to %.2f, middle %.2f | pulsed in its patch'%(q,1.66*rate[q],np.median(sc)*X[q],min(sc),max(sc),np.median(sc)),L)
