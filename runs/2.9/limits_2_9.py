# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,glob,os,re,numpy as np,collections
print('>> LIMITS on: starting signal over 0.15 of full, and 0 and 1 apart by more than 3')
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/'); CAT=json.load(open(os.path.expanduser('~/repo/checks/layout_catalog.json')))
LEN={'aachen':(2.18,1.62),'fez':(1.66,1.34),'marrakesh':(2.684,1.884)}; LK=np.array([1,2,3,4,6,9]); Kg=np.radians(np.arange(-180,180,.25)); tot=collections.defaultdict(list)
for c in LEN:
    for f in sorted(glob.glob(P+'ibm_%s/run*_results.npz'%c)):
        run=int(re.search(r'run(\d+)_',f).group(1)); z=np.load(f)
        if not any(k.startswith('K29|X') for k in z.files): continue
        e=[x for x in CAT if 'ibm_'+c in x['chips'] and run in x['runs']]
        if not e or not e[0].get('clock_to_witness'): print('>> no layout',c,run); continue
        e=e[0]; reg=collections.defaultdict(list); [reg[k.split('__L')[0]].append(int(k.split('__L')[1])) for k in z.files]; A=lambda a:z['%s__L%d'%(a,max(reg[a]))].astype(complex)
        F0=A('F0'); c0=F0.mean(0); d=A('F1').mean(0)-c0; sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2); lv=lambda a:(np.real((A(a)-c0)*np.conj(d))/abs(d)**2).mean(0); H=lambda a:(2*lv(a+'|X')-1)-1j*(2*lv(a+'|Y')-1)
        T0=H('T0'); WOF={int(k):v for k,v in e['clock_to_witness'].items()}; lit=set(e['looked_at']); every=[w for w in sorted(WOF) if w not in lit]; cut=[w for w in every if abs(T0[w])>.15 and sep[w]>3 and sep[WOF[w]]>3]; ts=np.array([t for t in(0,10,20,30,60,120) if 'T%d|X'%t in reg],float); HT=[H('T%d'%int(t)) for t in ts]; row=[]
        for W in(cut,every):
            ct=np.array([np.median(abs(h[W]/T0[W])) for h in HT]); pt=np.unwrap([np.angle(h[W]/T0[W]) for h in HT],axis=0); q=[np.polyfit(ts,pt[:,i],2) for i in range(len(W))]
            for off,l in zip((0,20),LEN[c]):
                hk=[H('K%d'%(k+off))[W]/T0[W] for k in LK]; kept=np.median(abs(hk[-1]))/np.interp(9*l,ts,ct); idle=np.array([np.polyval(x,LK*l) for x in q]).T; step=np.polyfit(LK,np.median(-np.degrees(np.unwrap(np.angle(hk),axis=0)-idle),1),1)[0]; ph=np.angle(np.array(hk)*np.exp(-1j*idle)); al=-np.degrees([Kg[np.argmax(np.cos(ph[:,i][:,None]-np.outer(LK,Kg)).sum(0))] for i in range(len(W))]); row.append((len(W),kept,step,np.median(al)))

            row.append((np.interp(9*LEN[c][1],ts,ct)/np.interp(9*LEN[c][0],ts,ct),))
        print('>>',c,run,'limits on, n %d: kept long %.3f short %.3f | turn step by step %+.2f %+.2f, at once %+.2f %+.2f || every row, n %d: kept %.3f %.3f | at once %+.2f %+.2f | left out: %s | short miss if it cost the long time %.3f'%(row[0][0],row[0][1],row[1][1],row[0][2],row[1][2],row[0][3],row[1][3],row[3][0],row[3][1],row[4][1],row[3][3],row[4][3],['q%d'%w for w in every if w not in cut],row[2][0]))
        for i,k in((0,'cut'),(3,'every')): tot[k,'long'].append(row[i][1]); tot[k,'short'].append(row[i+1][1])
R={k:'%.3f to %.3f'%(min(v),max(v)) for k,v in tot.items()}
for k,t in(('every','all neighbors in'),('cut','limits on')): print('>> %s: kept with the longer pulse %s' % (t,R[k,'long'])); print('>> %s: kept with the shorter pulse %s' % (t,R[k,'short']))
