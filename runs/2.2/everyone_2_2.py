# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,os,numpy as np
R=json.load(open(os.path.expanduser('~/repo/checks/reads_seat/look_up_jumps/split_rows.json')))
OLD=lambda r:r['chip'] in('fez','pittsburgh') and str(r['run']) in('901','902','903'); PH=lambda r:r['chip']=='phoenix'
def ci(x):
    x=np.array(x); o=[np.percentile(np.median(x[np.random.default_rng(s).integers(0,len(x),(4000,len(x)))],1),[2.5,97.5]) for s in(1,2)]; return '%.3f [%.3f, %.3f] seed 2 [%.3f, %.3f]'%(np.median(x),*o[0],*o[1])
print('Finding 2.2. Time under pulses over the same time waiting; middle run, 95% range from redrawing whole runs, 4,000 draws.')
for lab,S in(('every run, seven processors',R),('every run, six processors (phoenix beside)',[r for r in R if not PH(r)]),('as first counted: runs 901 to 903 on fez and pittsburgh out, phoenix out',[r for r in R if not PH(r) and not OLD(r)]),('the six runs left out before',[r for r in R if OLD(r)]),('phoenix alone',[r for r in R if PH(r)])):
    print('\n'+lab,'| runs',len(S))
    for k in('stretched','exp+gauss','interp'):
        t=[r['trap'][k] for r in S if k in r['trap']]
        print('  %-9s with a start cost %s | without one %s | plain waits read as pulses %s, n %d'%(k,ci([r['real'][k][1] for r in S]),ci([r['one'][k] for r in S]),'%.3f'%np.median(t) if t else '-',len(t)))
        print('            start cost, microseconds %s | runs at the edge of the fit (2.0): %d'%(ci([r['real'][k][0] for r in S]),sum(r['real'][k][1]>1.99 for r in S)))
print('\nplain waits read as pulses, by processor, every run')
for k in('stretched','exp+gauss','interp'): print(' ',k,{c:(len(t),round(float(np.median(t)),3)) for c in sorted({r['chip'] for r in R}) for t in [[r['trap'][k] for r in R if r['chip']==c and k in r['trap']]] if t})
