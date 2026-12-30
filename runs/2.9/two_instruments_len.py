# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,glob,os,re,numpy as np,collections,warnings
warnings.filterwarnings('ignore')
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/')
CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
LEN={'aachen':{'measure':2.18,'measure_2':1.62},'fez':{'measure':1.66,'measure_2':1.34},'marrakesh':{'measure':2.684,'measure_2':1.884}}
TAU=LEN
LK=[1,2,3,4,6,9]; rows=[]
for f in sorted(glob.glob(P+'*/run*_results.npz')):
    chip=f.split('/')[-2].replace('ibm_',''); run=re.search(r'run(\d+)_',f).group(1)
    z=np.load(f); keys=z.files
    if not any(k.startswith('K29|X') for k in keys) or chip not in TAU: continue
    e=[x for x in CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e or not e[0].get('clock_to_witness'): continue
    e=e[0]; A={}
    for k in keys:
        b,reg=k.split('__'); A.setdefault(b,{})[reg]=np.asarray(z[k]).astype(complex)
    A={b:v[sorted(v,key=lambda x:int(x[1:]))[-1]] for b,v in A.items()}
    c0=A['F0'].mean(0); dd=A['F1'].mean(0)-c0; sep=np.abs(dd)/np.sqrt((np.abs(A['F0']-c0)**2).mean(0)/2)
    lv={k:(np.real((v-c0)*np.conj(dd))/np.abs(dd)**2).mean(0) for k,v in A.items()}
    H=lambda a:(2*lv[a+'|X']-1)-1j*(2*lv[a+'|Y']-1); T0=H('T0'); WOF={int(k):v for k,v in e['clock_to_witness'].items()}
    W=[w for w in sorted(WOF) if abs(T0[w])>0.15 and sep[w]>3 and sep[WOF[w]]>3 and w not in e['looked_at']]
    if len(W)<5: continue
    ts=np.array([t for t in [0,10,20,30,60,120] if ('T%d|X'%t) in A],float); ks=np.array(LK,float)
    pt=np.unwrap([np.angle(H('T%d'%int(t))[W]/T0[W]) for t in ts],axis=0); qi=[np.polyfit(ts,pt[:,i],2) for i in range(len(W))]
    ct=np.array([np.median(np.abs(H('T%d'%int(t))[W]/T0[W])) for t in ts])
    out={}
    for lab,off in (('measure',0),('measure_2',20)):
        L=LEN[chip][lab]; idle=np.array([np.polyval(qi[i],ks*L) for i in range(len(W))]).T; cidle=np.interp(9*L,ts,ct)
        ph=np.unwrap([np.angle(H('K%d'%(k+off))[W]/T0[W]) for k in LK],axis=0)
        tm=np.median(-np.degrees(ph-idle),axis=1); out[lab]=(np.polyfit(ks,tm,1)[0], float(np.median(np.abs(H('K%d'%(9+off))[W]/T0[W])))/cidle)
    rows.append((chip,run,len(W),out))
json.dump(rows,open(os.path.expanduser('~/repo/checks/reads_seat/two_instruments_rows_len.json'),'w'))
print('job              clocks | turn deg/look: measure  measure_2 | coherence at 9 looks / idle: measure  measure_2')
by=collections.defaultdict(list)
for c,r,n,o in rows:
    print('%-10s %-5s %3d    | %+6.2f  %+6.2f | %.3f  %.3f'%(c,r,n,o['measure'][0],o['measure_2'][0],o['measure'][1],o['measure_2'][1])); by[c].append(o)
print('per chip (median over jobs): turn measure / measure_2 ; coherence ratio measure / measure_2')
for c,v in by.items():
    print('  %-10s turn %+.2f / %+.2f   coh %.3f / %.3f   jobs %d; measure_2 turns more on %d, loses more coherence on %d'%(c,np.median([o['measure'][0] for o in v]),np.median([o['measure_2'][0] for o in v]),np.median([o['measure'][1] for o in v]),np.median([o['measure_2'][1] for o in v]),len(v),sum(abs(o['measure_2'][0])>abs(o['measure'][0]) for o in v),sum(o['measure_2'][1]<o['measure'][1] for o in v)))
