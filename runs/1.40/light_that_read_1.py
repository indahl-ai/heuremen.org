# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Does a neighbor lose signal in the shots where a pulsed qubit read 1? 2 January 2027, defined after seeing the data.
The neighbors that clearly lost with two or more pulsed in the patch and no near tone. For each, the shots are split by whether a light read 1 on any of its eight pulses, for every one of the 39 lights. Loss a pulse is -ln(signal after eight pulses over signal after an equal wait) / 8, error from the shots.
The wait arm has no such readings, so its shots can't be dropped the same way, and that flatters the "without" number. The fairer split drops only shots where the light read 0 at pulse 1 and 1 later.
python3 light_that_read_1.py tones.json reach_run.zip, with gap_power.py beside it. Needs numpy. The lights are saved in the order of the list E, as the run's own script wrote them."""
import sys,os
DOC=__doc__; src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gap_power.py')).read(); exec(src[:src.index('\nfor c in (')].split('"""',2)[2].replace('N=Z.namelist()','NL=Z.namelist()').replace('for n in N if','for n in NL if')); print(DOC)
tn={k:{int(a):1000*b for a,b in T[k].items()} for k in ("fez","marrakesh")}
def bits(a,n): return np.unpackbits(a,axis=1)[:,::-1][:,:n]
def sets(c,runs=('spread','39')):
    f='deciding-runs/%s_distance_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    if 'spread' in runs: yield 'spread',j['info']['E_spread'],j['info']['S_spread'],z,[(i,m) for i,m in enumerate(j['meta']) if m['layout']=='spread' and m['N']==8]
    if '39' in runs:
        j=js('control-run/job_ibm_%s.json'%c); z=raw('control-run/raw_ibm_%s.npz'%c); yield '39',j['E'],j['S'],z,[(i,m) for i,m in enumerate(j['meta']) if m['arm']=='S' and m['K']==39 and m['N']==8]
def load(z,meta,nS,nE):
    o={}
    for i,m in meta:
        k=(m['mode'],m['setting']); F=1.-2*bits(z['fin_%d'%i],nS); L=np.stack([bits(z['m%d_%d'%(q,i)],nE) for q in range(8)]) if 'm0_%d'%i in z else None
        o.setdefault(k,[]).append((F,L))
    return {k:(np.concatenate([a for a,_ in v]),np.concatenate([b for _,b in v],1) if v[0][1] is not None else None) for k,v in o.items()}
amp=lambda O,m,mask=None:sum(c*(O[m,s][0] if mask is None else O[m,s][0][mask[s]]).mean(0) for c,s in ((1,'XX'),(1j,'YY')))
print('\nEACH LOSER WITH NO NEAR TONE, spread and 39-qubit runs. loss a pulse with all shots; then without shots where a light ever read 1: the three lights of all 39 that split the signal most, and every light in its own patch')
W={('marrakesh','spread'):[5,16,20,112,114,115,134],('marrakesh','39'):[16,112],('kingston','spread'):[130],('kingston','39'):[130]}
L=lambda a,d:-np.log(abs(a)/abs(d))/8
for (c,nm),Q in W.items():
    for n_,E,Sx,z,meta in sets(c,(nm,)):
        O=load(z,meta,len(Sx),39); d=amp(O,'D'); a=amp(O,'M'); N=len(O['M','XX'][0])
        for q in Q:
            k=list(Sx).index(q); T=[]
            for j,e in enumerate(E):
                h={s:O['M',s][1][:,:,j].any(0) for s in ('XX','YY')}; n1=sum(v.sum() for v in h.values())/2; n0=N-n1
                if n1<40 or n0<40: continue
                x=amp(O,'M',h)[k]; y=amp(O,'M',{s:~h[s] for s in h})[k]; T.append((abs(x-y)/np.hypot(1/np.sqrt(n1),1/np.sqrt(n0)),e,n1/N,L(y,d[k]),abs(x),abs(y),np.hypot(1/abs(y)/np.sqrt(n0),1/abs(d[k])/np.sqrt(N))/8))
            T.sort(reverse=True); own=[m for m in E if patch(m)==patch(q)]
            f=lambda t:'q%d%s 1 in %.0f%%: loss %.4f (%.4f), keeps %.2f vs %.2f, split %.1f'%(t[1],'*' if t[1] in own else '',100*t[2],t[3],t[6],t[4],t[5],t[0])
            h={s:O['M',s][1][:,:,[list(E).index(m) for m in own]].any((0,2)) for s in ('XX','YY')}; y=amp(O,'M',{s:~h[s] for s in h})[k]; n0=sum((~v).sum() for v in h.values())/2
            e0=np.hypot(1/abs(a[k]),1/abs(d[k]))/np.sqrt(N)/8
            print('  %s %s q%d loss %.4f (%.4f) | no patch light ever 1: %.4f (%.4f) on %.0f%%'%(c,nm,q,L(a[k],d[k]),e0,L(y,d[k]),np.hypot(1/abs(y)/np.sqrt(n0),1/abs(d[k])/np.sqrt(N))/8,100*n0/N)); [print('      ',f(t)) for t in T[:3]+[t for t in T[3:] if t[1] in own]]
def hop(a):
    d={a:0}; Q=[a]
    for u in Q:
        for v in nb[u]:
            if v not in d: d[v]=d[u]+1; Q.append(v)
    return d
L=lambda a,d:-np.log(abs(a)/abs(d))/8
for lamp,Q in ((119,[112,114,134]),(22,[16])):
    h_=hop(lamp); print('\nmarrakesh q%d, wired to'%lamp,sorted(nb[lamp]),'| links to',{q:h_[q] for q in Q},'| MHz',{q:round(abs(tn['marrakesh'][lamp]-tn['marrakesh'][q])) for q in Q})
    for nm in ('spread','39'):
        for n_,E,Sx,z,meta in sets('marrakesh',(nm,)):
            j=list(E).index(lamp); S0=list(Sx)
            for cp in ((0,1),(0,),(1,)):
                O=load(z,[(i,m) for i,m in meta if m['copy'] in cp],len(Sx),39); d=amp(O,'D'); a=amp(O,'M'); N=len(O['M','XX'][0]); B_={s:O['M',s][1][:,:,j] for s in ('XX','YY')}; h={s:v.any(0) for s,v in B_.items()}
                x=amp(O,'M',h); y=amp(O,'M',{s:~h[s] for s in h}); n1=sum(v.sum() for v in h.values())/2; n0=N-n1; sp=abs(x-y)/np.hypot(1/np.sqrt(n1),1/np.sqrt(n0))
                if len(cp)==2: print('  %s: read 1 at pulse 1 to 8 in'%nm,[round(100*np.mean([v[k].mean() for v in B_.values()]),1) for k in range(8)],'percent of shots; at least once %.0f%%'%(100*n1/N))
                for q in Q:
                    k=S0.index(q); e=lambda w,n:np.hypot(1/abs(w)/np.sqrt(n),1/abs(d[k])/np.sqrt(N))/8
                    print('    copies %s q%d: loss %.4f (%.4f), without those shots %.4f (%.4f); those shots keep %.2f and turn %.0f deg more, split %.1f errors'%(cp,q,L(a[k],d[k]),e(a[k],N),L(y[k],d[k]),e(y[k],n0),abs(x[k]),np.degrees(np.angle(x[k]/y[k])),sp[k]))
                if len(cp)==2:
                    o=np.argsort(-sp); print('    everybody split past 4 errors:',[('q%d'%S0[i],'%d links'%h_[S0[i]],round(sp[i],1),'loss %.4f to %.4f'%(L(a[i],d[i]),L(y[i],d[i]))) for i in o if sp[i]>4],'| of',len(S0),'| by links, middle split:',{g:round(float(np.median([sp[i] for i in range(len(S0)) if h_[S0[i]]==g])),1) for g in (1,2,3,4,5,6,7,8)})
print('\nCHANCE: same split on every light and every watched qubit, marrakesh spread, counted past 7 errors by links')
for n_,E,Sx,z,meta in sets('marrakesh',('spread',)):
    O=load(z,meta,len(Sx),39); N=len(O['M','XX'][0]); C={}; A_={}; who=[]
    for j,e in enumerate(E):
        h={s:O['M',s][1][:,:,j].any(0) for s in ('XX','YY')}; n1=sum(v.sum() for v in h.values())/2
        if n1<40 or N-n1<40: continue
        sp=abs(amp(O,'M',h)-amp(O,'M',{s:~h[s] for s in h}))/np.hypot(1/np.sqrt(n1),1/np.sqrt(N-n1)); H_=hop(e)
        for i,q in enumerate(Sx):
            g=min(H_[q],5); A_[g]=A_.get(g,0)+1
            if sp[i]>7: C[g]=C.get(g,0)+1; who.append(('q%d'%e,'q%d'%q,H_[q],round(float(sp[i]),1)))
    print('   ',{g:'%d of %d'%(C.get(g,0),A_[g]) for g in sorted(A_)},'(5 means five or more); four or more together: %d of %d'%(C.get(4,0)+C.get(5,0),A_[4]+A_[5])); print('   ',sorted(who,key=lambda w:-w[3])[:40])

print()
print('FAIRER: drop only shots where the light read 0 at pulse 1 and 1 later')
for lamp,Q,nm in ((119,[112,114,134],'spread'),(119,[112],'39'),(22,[16],'spread'),(22,[16],'39')):
    for n_,E,Sx,z,meta in sets('marrakesh',(nm,)):
        O=load(z,meta,len(Sx),39); N=len(O['M','XX'][0]); j=list(E).index(lamp); d=amp(O,'D'); a=amp(O,'M'); h={s:(~O['M',s][1][0,:,j].astype(bool))&O['M',s][1][1:,:,j].any(0) for s in ('XX','YY')}
        y=amp(O,'M',{s:~h[s] for s in h}); x=amp(O,'M',h); n1=sum(v.sum() for v in h.values())/2
        for q in Q: k=list(Sx).index(q); print('  q%d %s q%d: dropped %.0f%%, loss %.4f to %.4f (%.4f); dropped shots keep %.2f'%(lamp,nm,q,100*n1/N,L(a[k],d[k]),L(y[k],d[k]),np.hypot(1/abs(y[k])/np.sqrt(N-n1),1/abs(d[k])/np.sqrt(N))/8,abs(x[k])))
print('kingston q8, around q71, every light')
j=js('reach-run/job_reach_ibm_kingston.json'); z=raw('reach-run/raw_reach_ibm_kingston.npz')
for i,l in enumerate(j['info']['layouts']):
    if l['centre']!=71: continue
    E,Sx=l['E'],l['S']; meta=[(n,m) for n,m in enumerate(j['meta']) if m['layout']==i and m['N']==8]; O=load(z,meta,len(Sx),len(E)); N=len(O['M','XX'][0]); k=list(Sx).index(8); d=amp(O,'D'); a=amp(O,'M'); T=[]; print('  loss %.4f, lights'%L(a[k],d[k]),len(E))
    for n,e in enumerate(E):
        h={s:O['M',s][1][:,:,n].any(0) for s in ('XX','YY')}; n1=sum(v.sum() for v in h.values())/2
        if n1<40 or N-n1<40: continue
        x=amp(O,'M',h)[k]; y=amp(O,'M',{s:~h[s] for s in h})[k]; T.append((round(abs(x-y)/np.hypot(1/np.sqrt(n1),1/np.sqrt(N-n1)),1),'q%d'%e,'%.0f%%'%(100*n1/N),round(L(y,d[k]),4)))
    print('  ',sorted(T,reverse=True)[:4])
