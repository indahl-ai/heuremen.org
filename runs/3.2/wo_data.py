# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,pickle,datetime as dt,numpy as np
BASE='~/repo/qubit_map/open_data_unpacked/'
MAN=BASE+'24404529/raw/manacitra-v0.11.0.zip.d/dogma-guru-manacitra-23595de/data/ibm_fez/t19-readout-date1.json'
REF=BASE+'24837098/raw/blackbox-rocks-q-paper-repro-v2.1.3.zip.d/lxtececo-blackbox-rocks-q-paper-repro-9d7b256/paper/experiments/results/e18_published_calibration.json'
CV=pickle.load(open('~/repo/checks/claims_ours/cache_f157/cv.pkl','rb'))
def utc(s): return dt.datetime.fromisoformat(s.replace('Z','+00:00')).timestamp()
def near(chip,ts):
    t=CV[chip]['t']; j=int(np.argmin(abs(t-ts))); return j,(t[j]-ts)/3600
def sd(p,n): return np.sqrt(np.maximum(p,0.5/n)*np.maximum(1-p,0.5/n)/n)
def manacitra():
    d=json.load(open(MAN)); L=d['labels']; C=d['counts']; out={}
    for circ in ('S0','S1'):
        tot=np.zeros(156); n=0
        for lab,cnt in zip(L,C):
            if lab['circuit']!=circ: continue
            for bs,k in cnt.items(): tot+=k*np.array([int(x) for x in bs[::-1]]); n+=k
        out[circ]=(tot/n,n)
    ts=utc(d['meta']['utc']); j,lag=near('ibm_fez',ts); c=CV['ibm_fez']
    return dict(chip='fez',ts=ts,job=j,lag_h=lag,n=out['S0'][1],theirs_p10=out['S0'][0],theirs_p01=1-out['S1'][0],ours_p01=c['M'][j,:,1],ours_p10=c['M'][j,:,2],rec_p01=c['V'][j,:,1],rec_p10=c['V'][j,:,2],So10=c['S'][j,:,2],So01=c['S'][j,:,1])
def referee():
    d=json.load(open(REF)); rows=[]
    for jb in d['jobs']:
        ts=utc(jb['job_submitted_utc']); j,lag=near('ibm_marrakesh',ts); c=CV['ibm_marrakesh']
        for r in jb['registers']:
            for q in r['qubits']: rows.append(dict(q=q['qubit'],ts=ts,job=j,lag_h=lag,t01=q['measured_p_read0_given1'],t10=q['measured_p_read1_given0'],o01=c['M'][j,q['qubit'],1],o10=c['M'][j,q['qubit'],2],r01=c['V'][j,q['qubit'],1],r10=c['V'][j,q['qubit'],2],S01=c['S'][j,q['qubit'],1],S10=c['S'][j,q['qubit'],2]))
    return rows
if __name__=='__main__':
    m=manacitra(); print('MANACITRA fez: their job',dt.datetime.utcfromtimestamp(m['ts']),'shots/state',m['n'],'nearest our job index',m['job'],'lag h (ours minus theirs) %.3f'%m['lag_h'],'finite ours p10/p01',np.isfinite(m['ours_p10']).sum(),np.isfinite(m['ours_p01']).sum(),'record finite',np.isfinite(m['rec_p10']).sum())
    r=referee(); print('REFEREE marrakesh: readings',len(r),'lags h',sorted({round(x['lag_h'],2) for x in r}),'distinct qubits',len({x['q'] for x in r}),'shots implied: min nonzero step',min(x for y in r for x in (y['t01'],y['t10']) if x>0))
    for ch in ('ibm_fez','ibm_marrakesh'):
        t=CV[ch]['t']; g=np.diff(t)/3600
        print(ch,'our jobs',len(t),'consecutive-job gaps h: share 0.2-0.7 %.2f, share 0-1.0 %.2f'%(((g>=0.2)&(g<=0.7)).mean(),((g>=0)&(g<=1.0)).mean()))
