# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,json,numpy as np
B=os.path.expanduser('~/repo/arxiv_one_readout/control_run/'); X={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{84,86,144,13,15,111,113,115,119}}; wr=lambda x:(x+180)%360-180; bit=lambda a,k:(a[:,a.shape[1]-1-k//8]>>(k%8))&1
for c in X:
    J=json.load(open(B+f'job_ibm_{c}.json')); z=np.load(B+f'raw_ibm_{c}.npz'); S=J['S']; Z={}
    for N in(2,4,8):
        for md in'MD':
            v=[]
            for st in('XX','YY'): a=np.concatenate([z[f'fin_{i}'] for i,m in enumerate(J['meta']) if (m['arm'],m['mode'],m['N'],m['setting'])==('S',md,N,st)]); v.append(np.array([(1.-2*bit(a,k)).mean() for k in range(len(S))])); n=len(a)
            Z[md,N]=v[0]+1j*v[1]
    r={N:np.degrees(np.angle(Z['M',N]/Z['D',N])) for N in(2,4,8)}; e={N:np.degrees(np.sqrt((1/abs(Z['M',N])**2+1/abs(Z['D',N])**2)/n)) for N in r}; K=np.arange(-90,90,.02); L=sum(wr(r[N][:,None]-N*K)**2/(e[N][:,None]**2+4) for N in r); k=K[L.argmin(1)]; ek=1/np.sqrt(sum(N*N/(e[N]**2+4) for N in r))
    for lab,h in(('set-aside out',X[c]),('every seat in',set())):
        o=np.array([q not in h for q in S]); b=o&(abs(k)>10); s=o&(abs(k)>3*ek); print(c,lab,o.sum(),'over 10:',b.sum(),'past 3 errors',(b&s).sum(),'over 9',(o&(abs(k)>9)).sum(),'over 11',(o&(abs(k)>11)).sum(),'| all, minus',round(float((k[o]<0).mean()),2),'| past 3 errors, minus',(s&(k<0)).sum(),'plus',(s&(k>0)).sum(),[(S[i],round(float(k[i]),1),round(float(ek[i]),1),round(float(L[i].min()),1)) for i in np.where(s&(k>0))[0]],'| two pulses alone past 3 errors, minus',(o&(r[2]/e[2]<-3)).sum(),'plus',[(S[i],round(float(r[2][i]),1)) for i in np.where(o&(r[2]/e[2]>3))[0]])
    if c=='kingston': i=S.index(91); print('   q91 fit %.1f (%.1f), readings at 2, 4, 8 pulses %s, waits keep %s'%(k[i],ek[i],[round(float(r[N][i]),1) for N in r],[round(float(abs(Z['D',N][i])),2) for N in r]))
