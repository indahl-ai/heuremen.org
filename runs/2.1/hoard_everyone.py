# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys; TAG=sys.argv[1]; EXTRA={'marr':['marrakesh'],'all':['marrakesh','fez','kingston','pittsburgh','boston','phoenix','aachen'],'none3':[]}

import json,glob,os,re,sys,numpy as np,collections,warnings
warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.expanduser('~/repo/checks/tools')); import true_looks
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/')
CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
L={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'phoenix':1.94,'marrakesh':2.684,'aachen':2.18}
OUT=lambda c:set()
rows=[]; drops=collections.Counter()
for f in sorted(glob.glob(P+'*/run*_results.npz')):
    chip=f.split('/')[-2].replace('ibm_',''); run=re.search(r'run(\d+)_',f).group(1)
    if chip not in L or run in('901','902','903'): continue
    try: o=true_looks.ours(chip,run); cp=set(true_looks.copies(chip,run))
    except Exception: drops['no meta']+=1; continue
    lab={k:v for k,v in o.items() if k not in cp}
    if not lab: continue
    e=[x for x in CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e or not e[0].get('clock_to_witness'): drops['no catalog roles']+=1; continue
    e=e[0]; z=np.load(f); A={}
    for k in z.files:
        b,reg=k.split('__'); A.setdefault(b,{})[reg]=np.asarray(z[k]).astype(complex)
    A={b:v[sorted(v,key=lambda x:int(x[1:]))[-1]] for b,v in A.items()}
    if 'F0' not in A or 'T0|X' not in A: drops['no F0/T0']+=1; continue
    c0=A['F0'].mean(0); dd=A['F1'].mean(0)-c0; sep=np.abs(dd)/np.sqrt((np.abs(A['F0']-c0)**2).mean(0)/2)
    lv={k:(np.real((v-c0)*np.conj(dd))/np.abs(dd)**2).mean(0) for k,v in A.items()}
    H=lambda a:(2*lv[a+'|X']-1)-1j*(2*lv[a+'|Y']-1); T0=H('T0'); WOF={int(k):v for k,v in e['clock_to_witness'].items()}
    W=[w for w in sorted(WOF) if abs(T0[w])>0.15 and sep[w]>3 and sep[WOF[w]]>3 and w not in e['looked_at'] and w not in OUT(chip)]
    if len(W)<5: drops['fewer than 5 clocks']+=1; continue
    ts=np.array([t for t in [0,10,20,30,60,120] if ('T%d|X'%t) in A],float)
    if len(ts)<3: drops['idle arms missing']+=1; continue
    ci=np.array([np.median(np.abs(H('T%d'%int(t))[W]/T0[W])) for t in ts])
    rec={}
    for k,n in lab.items():
        if 'K%d|X'%k not in A or n>32: continue
        t=n*L[chip]; idle=np.exp(np.interp(t,ts,np.log(np.maximum(ci,1e-3))))
        rec[n]=float(np.median(np.abs(H('K%d'%k)[W]/T0[W])))/idle
    rows.append(dict(chip=chip,run=run,n=len(W),r=rec,date=json.load(open(f.replace('results.npz','meta.json'))).get('start_time','')[:10]))
json.dump(rows,open(os.path.expanduser('~/work/second check/held_back_in/hoard_rows_'+TAG+'.json'),'w'))
print('runs read %d; dropped %s'%(len(rows),dict(drops)))
by=collections.defaultdict(list)
for r in rows: by[r['chip']].append(r)
print('chip        runs days | coherence after k looks / matched idle, median over runs [runs within 0.95-1.05 / runs]: k=2   k=4   k=6/8  k=9   k=16  k=32')
for c,v in sorted(by.items()):
    days=len({r['date'] for r in v}); out=[]
    for ks in ((2,),(4,),(6,8),(9,),(16,),(32,)):
        vals=[r['r'][k] for r in v for k in ks if k in r['r']]
        out.append('%.3f[%d/%d]'%(np.median(vals),sum(0.95<=x<=1.05 for x in vals),len(vals)) if vals else '   -   ')
    print('%-10s %4d %4d | '%(c,len(v),days)+'  '.join(out))
allv=[x for r in rows for k,x in r['r'].items() if k<=9]; print('all chips, k<=9: median %.3f, IQR %.3f-%.3f, within 0.95-1.05: %d of %d'%(np.median(allv),np.percentile(allv,25),np.percentile(allv,75),sum(0.95<=x<=1.05 for x in allv),len(allv)))

for c,v in sorted(by.items()):
    x=[y for r in v for k,y in r['r'].items() if k<=9]; print(c,'inside',sum(.95<=y<=1.05 for y in x),'of',len(x),'above',sum(y>1.05 for y in x),'below',sum(y<.95 for y in x))
