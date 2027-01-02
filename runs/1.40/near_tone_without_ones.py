# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Are the losses that come with a near tone caused by pulsed qubits that read 1? 2 January 2027, defined after seeing the data.
Takes every clear loss with a near tone in the runs with 39 pulsed qubits, drops the shots where a light within three links read 1, and counts who still clearly loses. Two ways: read 0 at pulse 1 and 1 later, or ever read 1. The six clear losses in the runs with ten or one pulsed aren't split.
python3 near_tone_without_ones.py tones.json reach_run.zip, with gap_power.py and close_tone_loss.py beside it. Needs numpy."""
import sys,os
D=os.path.dirname(os.path.abspath(__file__)); t=open(os.path.join(D,'close_tone_loss.py')).read(); DOC=__doc__
t=t[:t.index("print('1. THE READINGS")]; g={'__file__':os.path.join(D,'x.py'),'__doc__':''}; import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(t,g)
print(DOC); np,H,TN,js,raw,patch=[g[k] for k in ('np','H','TN','js','raw','patch')]
bits=lambda a,n:np.unpackbits(a,axis=1)[:,::-1][:,:n]
def runs(c):
    f='reach-run/%s_reach_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    for i,l in enumerate(j['info']['layouts']): yield 'around q%d'%l['centre'],l['E'],l['S'],z,[(n,m) for n,m in enumerate(j['meta']) if m['layout']==i and m['N']==8]
    f='deciding-runs/%s_distance_ibm_'+c; j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
    for l in ('ball','spread'): yield l,j['info']['E_'+l],j['info']['S_'+l],z,[(n,m) for n,m in enumerate(j['meta']) if m['layout']==l and m['N']==8]
    for d in ('control-run',)+(('dose-repeat',) if c=='fez' else ()):
        j=js(d+'/job_ibm_%s.json'%c); z=raw(d+'/raw_ibm_%s.npz'%c); yield d+' 39',j['E'],j['S'],z,[(n,m) for n,m in enumerate(j['meta']) if m['arm']=='S' and m['K']==39 and m['N']==8]
out=[]
for c in ('fez','marrakesh','kingston'):
    t=TN[c]
    for nm,E,Sx,z,meta in runs(c):
        F={};G={}
        for i,m in meta:
            k=m['mode'],m['setting']; F.setdefault(k,[]).append(1.-2*bits(z['fin_%d'%i],len(Sx)))
            if m['mode']=='M': G.setdefault(k,[]).append(np.stack([bits(z['m%d_%d'%(p,i)],len(E)) for p in range(8)]).astype(bool))
        F={k:np.concatenate(v) for k,v in F.items()}; G={k:np.concatenate(v,1) for k,v in G.items()}; late={k:~v[0]&v[1:].any(0) for k,v in G.items()}; ever={k:v.any(0) for k,v in G.items()}
        N=len(F['M','XX']); d=F['D','XX'].mean(0)+1j*F['D','YY'].mean(0); a=F['M','XX'].mean(0)+1j*F['M','YY'].mean(0)
        for i,q in enumerate(Sx):
            if patch(q) is None: continue
            own=sum(patch(m)==patch(q) for m in E); nr=any(patch(m)!=patch(q) and abs(t[m]-t[q])<=10 and H[q][m]<=8 for m in E)
            L=lambda w,n:(-np.log(max(abs(w),1e-9)/abs(d[i]))/8,np.hypot(1/max(abs(w),1e-9)/np.sqrt(n),1/abs(d[i])/np.sqrt(N))/8)
            l,e=L(a[i],N)
            if not(nr and l>3*e): continue
            J=[n for n,m in enumerate(E) if H[q][m]<=3]; r=[]
            for h in (late,ever):
                k={s:~h['M',s][:,J].any(1) for s in ('XX','YY')}; n=sum(v.sum() for v in k.values())/2; w=F['M','XX'][k['XX'],i].mean()+1j*F['M','YY'][k['YY'],i].mean(); r.append(L(w,n)+(n/N,))
            out.append((own>1,c,'q%d'%q,nm,l,e,r,len(J)))
for two in (False,True):
    v=[o for o in out if o[0]==two]; print('two or more in patch' if two else 'at most one in patch',len(v),'losers')
    for w,x in ((0,'read 0 first and 1 later'),(1,'ever read 1')):
        s=[o for o in v if o[6][w][0]>3*o[6][w][1]]; ra=[o[6][w][0]/o[4] for o in v]; print('   dropping shots where a light within three links',x,': still clear',len(s),'| loss after over before, middle %.2f, quarter %.2f and %.2f; under half in %d; with no light that close, so nothing dropped, %d; of the other %d, still clear %d'%(np.median(ra),*np.quantile(ra,[.25,.75]),sum(x<.5 for x in ra),sum(o[7]==0 for o in v),sum(o[7]!=0 for o in v),sum(o[7]!=0 for o in s)))
        print('      no longer clear:',[(o[1][:5],o[2],o[3],'%.4f to %.4f (%.4f)'%(o[4],o[6][w][0],o[6][w][1])) for o in v if o not in s])
