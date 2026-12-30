# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,os,numpy as np
R=json.load(open(os.path.expanduser('~/repo/checks/reads_seat/look_up_jumps/split_rows.json')))
S=[r for r in R if r['chip']!='phoenix' and not(r['chip'] in('fez','pittsburgh') and str(r['run']) in('901','902','903'))]; print('runs',len(S))
for k in('stretched','exp+gauss','interp'):
    v=[r['trap'][k] for r in S if k in r['trap']]; print(k,'n',len(v),'runs pooled %.3f'%np.median(v),{c:(len(x),round(float(np.median(x)),3)) for c in sorted({r['chip'] for r in S}) for x in [[r['trap'][k] for r in S if r['chip']==c and k in r['trap']]]},'middle of chip middles %.3f'%np.median([np.median([r['trap'][k] for r in S if r['chip']==c and k in r['trap']]) for c in {r['chip'] for r in S}]))
