# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Do the losses come back? The same 39 pulsed qubits on marrakesh and kingston, run again on 30 days, 31 October to 11 December 2026. Read 2 January 2027, defined after seeing the data.
Loss a pulse is -ln(signal after eight pulses over signal after an equal wait) / 8, error from the shots, 4,000 a setting. Clear means past three errors. Near tone: a qubit pulsed in another patch, eight links away or less, within 10 MHz; both limits were picked on the October runs. Kingston is read with fez's tones, an assumption.
python3 thirty_days.py tones.json reach_run.zip thirty_days.zip, with gap_power.py and close_tone_loss.py beside it. Needs numpy. Averages are weighted by one over the error squared."""
import sys,io,os,json,zipfile,contextlib
DOC=__doc__; ZP=sys.argv[3]; src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'close_tone_loss.py')).read()
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("print('1. THE READINGS")].split('"""',2)[2].replace('DOC=__doc__','pass').replace('print(DOC)','pass'))
print(DOC); M=zipfile.ZipFile(ZP); bits=lambda a,n:np.unpackbits(a,axis=1)[:,::-1][:,:n]
D={}
for c in ('marrakesh','kingston'):
    lay=json.loads(M.read('thirty_days/%s_layout.json'%c)); E,S=lay['pulsed'],lay['watched']; V=[]
    for f in sorted(n for n in M.namelist() if n.startswith('thirty_days/%s_2'%c)):
        z=np.load(io.BytesIO(M.read(f))); F={k:1.-2*bits(z[k],len(S)) for k in ('wait_x','wait_y','pulsed_x','pulsed_y')}; n=len(F['wait_x']); w=F['wait_x'].mean(0)+1j*F['wait_y'].mean(0); p=F['pulsed_x'].mean(0)+1j*F['pulsed_y'].mean(0)
        ones={s:sum(bits(z['light_%s_%d'%(s,k)],len(E)).astype(int) for k in range(1,9)) for s in 'xy'}
        V.append(dict(day=f[-12:-4],loss=-np.log(abs(p)/abs(w))/8,e=np.hypot(1/abs(p),1/abs(w))/np.sqrt(n)/8,w=abs(w),p=abs(p),F=F,ones=ones))
    D[c]=(E,S,V); print('%s: %d days, %s to %s, %d pulsed, %d watched'%(c,len(V),V[0]['day'],V[-1]['day'],len(E),len(S)))
rows=[]
for c,(E,S,V) in D.items():
    X=np.array([v['loss'] for v in V]); e=np.array([v['e'] for v in V]); W=np.array([v['w'] for v in V]); t=TN[c]
    for i,q in enumerate(S):
        mine=patch(q); own=[m for m in E if mine is not None and patch(m)==mine]; nr=[m for m in E if m not in own and abs(t[m]-t[q])<=10 and H[q][m]<=8]; a=1/e[:,i]**2
        rows.append(dict(c=c,q=q,inside=mine is not None,lit=len(own),near=nr,lost=int((X[:,i]>3*e[:,i]).sum()),gain=int((X[:,i]<-3*e[:,i]).sum()),n=len(V),av=(X[:,i]*a).sum()/a.sum(),ae=a.sum()**-.5,w=np.median(W[:,i])))
half=lambda r:r['lost']>r['n']/2
print('\n1. CLEAR LOSS ON MORE THAN HALF OF THE DAYS, neighbors inside a patch')
for nm,f in (('near tone',lambda r:r['near']),('no near tone',lambda r:not r['near'])):
    v=[r for r in rows if r['inside'] and f(r)]; print('%s: %d of %d neighbors | single readings %s of %s lost clearly, %d gained clearly | lost clearly on 10 days or more %d | by processor %s | with at most one pulsed in the patch %d of %d'%(nm,sum(map(half,v)),len(v),format(sum(r['lost'] for r in v),','),format(sum(r['n'] for r in v),','),sum(r['gain'] for r in v),sum(r['lost']>=10 for r in v),', '.join('%s %d of %d'%(c,sum(half(r) for r in v if r['c']==c),sum(r['c']==c for r in v)) for c in D),sum(half(r) for r in v if r['lit']<2),sum(r['lit']<2 for r in v)))
v=[r for r in rows if r['inside'] and half(r)]; print('the %d by name:'%len(v),'; '.join('%s q%d %d days, %.3f a pulse (%.4f)'%(r['c'],r['q'],r['lost'],r['av'],r['ae']) for r in sorted(v,key=lambda r:-r['lost'])))
print('two or more pulsed in the patch: %d of the %d, and %d of all %d with a near tone'%(sum(r['lit']>1 for r in v),len(v),sum(r['inside'] and bool(r['near']) and r['lit']>1 for r in rows),sum(r['inside'] and bool(r['near']) for r in rows)))
two=[r for r in rows if r['inside'] and r['lit']>1]; print('among neighbors with two or more pulsed in the patch: near tone %d of %d, no near tone %d of %d'%(sum(half(r) for r in two if r['near']),sum(bool(r['near']) for r in two),sum(half(r) for r in two if not r['near']),sum(not r['near'] for r in two)))
print('no near tone, by days lost:','; '.join('%s q%d %d'%(r['c'],r['q'],r['lost']) for r in sorted([r for r in rows if r['inside'] and not r['near'] and r['lost']],key=lambda r:-r['lost'])))
print('the qubits between patches:','; '.join('%s q%d %d days, %s'%(r['c'],r['q'],r['lost'],'near tone' if r['near'] else 'none') for r in rows if not r['inside']))
g=lambda c,q:next(r for r in rows if r['c']==c and r['q']==q)
print('\n1b. THE SAME LAYOUT IN OCTOBER: who clearly lost then, and on how many of the 30 days since (neighbors inside a patch)')
tot2={1:[0,0],0:[0,0]}; joined=[]
for c in ('marrakesh','kingston'):
    j=js('deciding-runs/job_distance_ibm_%s.json'%c); z=raw('deciding-runs/raw_distance_ibm_%s.npz'%c); So=j['info']['S_spread']; A={}
    for i,m in enumerate(j['meta']):
        if m['layout']=='spread' and m['N']==8: A.setdefault((m['mode'],m['setting']),[]).append(1.-2*bits(z['fin_%d'%i],len(So)))
    A={k:np.concatenate(v) for k,v in A.items()}; w,p=[abs(A[m,'XX'].mean(0)+1j*A[m,'YY'].mean(0)) for m in 'DM']; lo=-np.log(p/w)/8; le=np.hypot(1/p,1/w)/np.sqrt(len(A['D','XX']))/8
    for near_ in (1,0):
        v=sorted([(g(c,q)['lost'],q,lo[i]) for i,q in enumerate(So) if g(c,q)['inside'] and bool(g(c,q)['near'])==bool(near_) and lo[i]>3*le[i]],reverse=True); h=sum(x[0]>15 for x in v); tot2[near_][0]+=h; tot2[near_][1]+=len(v)
        print('%s, %s: %d lost in October, %d of them lost again on more than half of the days:'%(c,'near tone' if near_ else 'no near tone',len(v),h),'; '.join('q%d %d'%(q,d) for d,q,_ in v))
    joined+=[(g(c,q)['lost'],c,q,bool(g(c,q)['near'])) for i,q in enumerate(So) if g(c,q)['inside'] and not lo[i]>3*le[i]]
print('both processors: near tone %d of %d came back, no near tone %d of %d'%(*tot2[1],*tot2[0]))
for near_ in (True,False): v=[x for x in joined if x[3]==near_]; m=max(v)[0]; print('no clear loss in October, %s: %d neighbors, %d of them lost on more than half of the days since; the most is %d days:'%('near tone' if near_ else 'no near tone',len(v),sum(x[0]>15 for x in v),m),', '.join('%s q%d'%x[1:3] for x in v if x[0]==m))
print('\n2. THE OCTOBER LOSERS WITH NO NEAR TONE, over the 30 days')
for q in (5,16,20,112,114,115,134): r=g('marrakesh',q); print('marrakesh q%d: average %.4f (%.4f), lost clearly on %d of %d days, gained on %d'%(q,r['av'],r['ae'],r['lost'],r['n'],r['gain']))
print('the seven together: %d of %d readings'%(sum(g('marrakesh',q)['lost'] for q in (5,16,20,112,114,115,134)),7*30)); r=g('kingston',130); print('kingston q130: lost clearly on %d of %d days, gained on %d, signal after the wait alone %.2f on the middle day'%(r['lost'],r['n'],r['gain'],r['w']))
print('\n3. HOW LONG THE LIGHT STAYED AT 1. Signal kept in those shots, next to the shots where it never read 1; the direction is kept')
def month(l,q):
    E,S,V=D['marrakesh']; return [(v['F']['pulsed_x'][:,S.index(q)],v['F']['pulsed_y'][:,S.index(q)],v['ones']['x'][:,E.index(l)],v['ones']['y'][:,E.index(l)]) for v in V]
def october(l,q):
    j=js('deciding-runs/job_distance_ibm_marrakesh.json'); z=raw('deciding-runs/raw_distance_ibm_marrakesh.npz'); E,S=j['info']['E_spread'],j['info']['S_spread']; A={}
    for i,m in enumerate(j['meta']):
        if m['layout']=='spread' and m['N']==8 and m['mode']=='M': A.setdefault(m['setting'],[]).append((1.-2*bits(z['fin_%d'%i],len(S))[:,S.index(q)],sum(bits(z['m%d_%d'%(k,i)],len(E)).astype(int)[:,E.index(l)] for k in range(8))))
    A={s:[np.concatenate(x) for x in zip(*v)] for s,v in A.items()}; return [(A['XX'][0],A['YY'][0],A['XX'][1],A['YY'][1])]
for l,q in ((22,16),(119,134),(119,112),(119,114)):
    for nm,sets in (('October',october(l,q)),('30 days',month(l,q))):
        tot=sum(len(s[2])+len(s[3]) for s in sets); out=[]
        for lab,lo,hi in (('once or more',1,8),('once',1,1),('three times or more',3,8)):
            num=den=0; n=0
            for fx,fy,cx,cy in sets:
                a=(cx>=lo)&(cx<=hi); b=(cy>=lo)&(cy<=hi); n+=int(a.sum()+b.sum()); yx,yy=fx[cx==0].mean(),fy[cy==0].mean(); num+=fx[a].sum()*yx+fy[b].sum()*yy; den+=a.sum()*yx**2+b.sum()*yy**2
            out.append('%s in %.1f%% of shots, keeps %.2f (%.2f)'%(lab,100*n/tot,num/den,den**-.5))
        print('q%d by q%d, %s: '%(q,l,nm)+'; '.join(out))
with open('thirty_days_names.txt','w') as f:
    f.write('processor\tneighbor\tinside_a_patch\tpulsed_in_its_patch\tnear_tone_lights\tdays_lost\tdays_gained\tdays\taverage_loss_a_pulse\terror\twait_signal_middle_day\n')
    for r in rows: f.write('%s\t%d\t%s\t%d\t%s\t%d\t%d\t%d\t%.4f\t%.4f\t%.2f\n'%(r['c'],r['q'],'yes' if r['inside'] else 'no',r['lit'],' '.join(map(str,r['near'])) or 'none',r['lost'],r['gain'],r['n'],r['av'],r['ae'],r['w']))
