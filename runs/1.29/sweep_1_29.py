# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
for c in('fez','kingston','marrakesh'):
    J=json.load(open(A+'dd_run/job_dd_ibm_%s.json'%c)); S=J['info']['S']; Z=np.load(A+'dd_run/raw_dd_ibm_%s.npz'%c); N=(2,4,8,16); Sc,C=control(c); assert Sc==S; kc=fit({n:angle(C,n) for n in(2,4,8)})[0]
    for dd in('off','on'):
        H=arms(J,Z,156,lambda m:(m['mode'],m['N'],m['setting'][0]) if m['dd']==dd else None); H={k:(v[S],n) for k,(v,n) in H.items()}; D={n:angle(H,n) for n in N}; k=fit(D)[0]; k8=fit({n:D[n] for n in(2,4,8)})[0]; live=np.min([abs(H[a,n][0]) for a in 'MD' for n in N],0)>5/np.sqrt(H['M',2][1])
        if dd=='off': near=(abs((k8-kc+90)%180-90)<2).sum(); print('\n%s CHECK, echo off: %d of 117 within 2 degrees a pulse of their own control-run turn'%(c,near)); assert near>60
        print('%-9s echo %-3s all %d: middle %s | without 16 pulses %.2f | alive in every arm %d: %.2f | past 22.5: %s'%(c,dd,len(S),med(-k),np.median(-k8),live.sum(),np.median(-k[live]),['q%d %.0f'%(S[i],-k[i]) for i in np.where(abs(k)>22.5)[0]]))
