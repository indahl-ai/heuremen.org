# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys,csv,collections as C,re; P='~/repo/checks/claims_stack/shot_jumps/'; sys.path.insert(0,P); sys.argv=['x']; import shot_jumps as J, numpy as np
job=[x for x in J.JOBS if x[0]=='echo run'][0]; g=np.random.default_rng(3); B=C.defaultdict(list)
rows=[l.split('\t') for l in open(P+'echo_hops.tsv').read().split('\n')[1:] if l]; best={}
for r in rows:
    t,e=float(r[10]),float(r[11]);
    if abs(t)>max(40,5*e) and abs(t)/e>best.get((r[0],r[1]),(0,))[0]: best[r[0],r[1]]=(abs(t)/e,float(r[2]),float(r[3]))
D={}; labs=C.Counter()
for c in J.CH:
    for kind,l,names,b,m in J.series(job[0],job[1],job[2],c):
        if kind!='dark': continue
        w=l.split(' [')[0]; labs[c,w]+=1; D.setdefault((c,m.get('dd'),m.get('N',m.get('K')),m['setting'][0]),[]).append((names,1-2.*b))
print('circuits:',list(labs.items())[:6],'...',len(labs)); ks=sorted({k[1:3] for k in D},key=str); print('settings',ks)
def arrow(c,dd,n,q,f,t,sh=False):
    o={}
    for s in 'XY':
        v=[]
        for names,b in D[c,dd,n,s]:
            x=b[:,names.index(q)]; x=g.permutation(x) if sh else x; k=np.arange(len(x)); on=(k>=f*len(x))&(k<t*len(x)); v.append((x[on].sum(),on.sum(),x[~on].sum(),(~on).sum()))
        v=np.sum(v,0); o[s]=(v[0]/v[1],v[2]/v[3],(v[0]+v[2])/(v[1]+v[3]),v[1]/(v[1]+v[3]))
    return [o['X'][i]+1j*o['Y'][i] for i in range(3)]+[o['X'][3]]
N=sorted({k[2] for k in D}); dds=sorted({str(k[1]) for k in D}); real={str(k[1]):k[1] for k in D}
for c,q in (('kingston','q6'),('kingston','q77'),('fez','q5'),('marrakesh','q2')):
    _,f,t=best[c,q]; print(c,q,'%.3f to %.3f'%(f,t),' | '.join('%s: '%d+' '.join('%s:%+.0f'%(n,np.degrees(np.angle(a[0]/a[1]))) for n in N if (c,real[d],n,'X') in D for a in [arrow(c,real[d],n,q,f,t)]) for d in dds))
n8=[n for n in N if n in (8,)] or [N[3]]; tot=[]
print('\nname | length, all shots together | split at the hop | shuffled gain | the shots\' share on the stretch'); off=[d for d in dds if re.search('off|0|False|none',d,re.I)][:1] or dds[:1]; print('flips-off label used:',off,'waits',n8)
for (c,q),(s,f,t) in sorted(best.items(),key=lambda x:-x[1][0]):
    a=arrow(c,real[off[0]],n8[0],q,f,t); sp=a[3]*abs(a[0])+(1-a[3])*abs(a[1]); z=[(lambda y:y[3]*abs(y[0])+(1-y[3])*abs(y[1])-abs(y[2]))(arrow(c,real[off[0]],n8[0],q,f,t,True)) for _ in range(20)]; tot.append((c,q,abs(a[2]),sp)); print('   %-15s %.3f | %.3f | %.3f | %.2f'%(c+' '+q,abs(a[2]),sp,np.mean(z),a[3]))
