# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Does a matching readout tone take a neighbor's signal from anywhere on the chip, or only from the qubit four places over in its row? 2 January 2027, defined after the data.
Kept = a neighbor's signal after eight pulses over its signal after an equal wait, same job. Every neighbor in. The ones whose waiting signal is under 0.1 are counted apart. Each reading is in one line only.
Row partner = four places over in the same row, or for a bridge the next bridge on the same line. Match = readout tones within 3.5 MHz, a line picked after looking; the counts at 2, 5 and 10 MHz are beside it.
Tones: IBM's settings files of January 2025 for fez and marrakesh. Kingston's are not published, so fez's are used for it, which is an assumption.
Needs numpy, tones.json (argument 1) and reach_run.zip (argument 2)."""
import io,json,sys,zipfile,collections,numpy as np
T=json.load(open(sys.argv[1])); Z=zipfile.ZipFile(sys.argv[2]); N=Z.namelist()
def get(end):
    p=[n for n in N if n.endswith(end)]; assert len(p)==1,(end,p); return Z.read(p[0])
js=lambda p:json.loads(get(p)); raw=lambda p:np.load(io.BytesIO(get(p)))
def xy(q): r,k=divmod(q,20); return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
partner=lambda q,e:xy(q)[1]==xy(e)[1] and abs(xy(q)[0]-xy(e)[0])==4
R=[]; nb=collections.defaultdict(set)
for a,b in js('reach-run/job_reach_ibm_fez.json')['info']['coupling_edges']: nb[a].add(b); nb[b].add(a)
def patch(q):
    if q%20<16: return (q%20//4,q//40)
    s={patch(m) for m in nb[q]}; return s.pop() if len(s)==1 else None
def size(z,meta,S,ok,mode):
    v=[]
    for st in ('XX','YY'):
        b=np.concatenate([np.unpackbits(z['fin_%d'%i],axis=1)[:,::-1][:,:len(S)] for i,m in enumerate(meta) if m['mode']==mode and m['setting']==st and m['N']==8 and ok(m)]); v.append(1-2*b.mean(0))
    return np.hypot(*v)
def add(c,run,lit,S,z,meta,ok):
    t={int(k):1000*v for k,v in T['fez' if c=='kingston' else c].items()}; w=size(z,meta,S,ok,'D'); p=size(z,meta,S,ok,'M')
    for i,q in enumerate(S):
        g=lambda E:min((abs(t[q]-t[e]),e) for e in E) if E else (1e9,None)
        R.append(dict(c=c,run=run,q=q,w=w[i],k=p[i]/w[i],row=g([e for e in lit if partner(q,e)]),other=g([e for e in lit if not partner(q,e)]),lit=patch(q) is not None and patch(q) in {patch(e) for e in lit}))
for c in ('fez','marrakesh','kingston'):
    f='reach-run/%s_reach_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    for i,l in enumerate(j['info']['layouts']): add(c,'around q%d'%l['centre'],l['E'],l['S'],z,j['meta'],lambda m:m['layout']==i)
    f='deciding-runs/%s_distance_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    for l in ('ball','spread'): add(c,'third run, '+l,j['info']['E_'+l],j['info']['S_'+l],z,j['meta'],lambda m:m['layout']==l)
    for d in ('control-run',)+(('dose-repeat',) if c=='fez' else ()):
        j=js(d+'/job_ibm_%s.json'%c); z=raw(d+'/raw_ibm_%s.npz'%c)
        for lay,K,arm,lit in (('39',39,'S',j['E']),('ten',10,'C',j['K10']),('one',1,'C',j['K1'])): add(c,d+' '+lay,lit,j['S'],z,j['meta'],lambda m:m['arm']==arm and m['K']==K)
print(__doc__); print('\nReadings:',len(R))
def say(V): L=[r for r in V if r['k']<.5]; return '%d of %d readings lost over half (%d of %d neighbors)'%(len(L),len(V),len({(r['c'],r['q']) for r in L}),len({(r['c'],r['q']) for r in V}))
for lab,A in (('OWN PATCH DARK, or between patches',[r for r in R if not r['lit'] and r['w']>=.1]),('OWN PATCH PULSED',[r for r in R if r['lit'] and r['w']>=.1]),('WAITING SIGNAL UNDER 0.1, patch dark',[r for r in R if not r['lit'] and r['w']<.1]),('WAITING SIGNAL UNDER 0.1, patch pulsed',[r for r in R if r['lit'] and r['w']<.1])):
    print('\n'+lab)
    for m in (3.5,2,5,10):
        print('  match = within %g MHz'%m)
        assert sum(r['row'][0]<1e9 for r in A)+sum(r['row'][0]>=1e9 for r in A)==len(A)
        print('    row partner pulsed, tones match       :',say([r for r in A if r['row'][0]<m]))
        print('    row partner pulsed, tones do not match:',say([r for r in A if m<=r['row'][0]<1e9]))
        print('    row partner dark, a match elsewhere   :',say([r for r in A if r['row'][0]>=1e9 and r['other'][0]<m]))
        print('    row partner dark, no match anywhere   :',say([r for r in A if r['row'][0]>=1e9 and r['other'][0]>=m]))
print('\nEVERY READING THAT LOST OVER HALF')
for r in sorted(R,key=lambda r:r['k']):
    if r['k']<.5: print('  %-9s q%-3d %-20s kept %.3f of %.3f | patch %s | row partner %s | closest other tone q%d, %.1f MHz'%(r['c'],r['q'],r['run'],r['k']*r['w'],r['w'],'pulsed' if r['lit'] else 'dark',('q%d, %.1f MHz'%r['row'][::-1]) if r['row'][1] is not None else 'dark',r['other'][1],r['other'][0]))
print('\nQ80 IN EVERY LAYOUT')
for r in R:
    if r['q']==80: print('  %-9s %-20s %.3f after the pulses, %.3f after the wait, kept %.2f | row partner %s'%(r['c'],r['run'],r['k']*r['w'],r['w'],r['k'],('q%d, %.1f MHz'%r['row'][::-1]) if r['row'][1] is not None else 'dark'))
