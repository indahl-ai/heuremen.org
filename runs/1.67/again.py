# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,numpy as np
H=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/');pm=lambda a,n:1-2.*np.unpackbits(a,axis=1)[:,::-1][:,:n]
W=lambda x:(x+180)%360-180
def pred(tau,T):
    n=400;dt=T/n;x=0;s=[];a=0
    for i in range(8*n): x+=dt-x*dt/tau; a+=x*dt; s.append(a)
    return (s[8*n-1]/8)/(s[4*n-1]/4)
rng=np.random.default_rng(1)
for c,L in(('kingston',545),('marrakesh',671)):
    T=L*4e-3;A=[];B=[];Z=[];S=None
    for d in sorted(glob.glob(H+f'day_*_ibm_{c}')):
        S0=json.load(open(d+'/job_clock.json'))['S'];S=S or S0;assert S==S0
        C=np.load(d+'/raw_C.npz');z=np.array([[[pm(C[f'fin_{4*n+2*x+m}'],len(S)).mean(0) for x in(0,1)] for m in(0,1)] for n in(0,1)]);z=z[:,:,0]+1j*z[:,:,1]
        Z.append(z);a=np.degrees(np.angle(z[0,1]/z[0,0]));b=np.degrees(np.angle(z[1,1]/z[1,0]));A.append(a/4);B.append((2*a+W(b-2*a))/8)
    a,b=np.median(A,0),np.median(B,0)
    print(f'\n{c}: {len(A)} days, {len(S)} neighbors, pulse {T:.2f} us')
    for nm,k in(('turn 2 to 14 a pulse (eight pulses can be read without a wrap)',(abs(a)>=2)&(abs(a)<=14)),('over 14 (wrap picked from four pulses, so weaker)',abs(a)>14),('under 2 (too small for a ratio)',abs(a)<2)):
        r=b[k]/a[k]
        if nm[0]=='u': print('  ',nm,int(k.sum()),'middle change 4 to 8, degrees a pulse %.2f'%np.median(abs(b[k])-abs(a[k])));continue
        q=[np.median(rng.choice(r,len(r))) for _ in range(4000)]
        print('  ',nm,int(k.sum()),'neighbors: turn a pulse at 8 over at 4, middle %.3f (95%% %.3f to %.3f), over 1.2: %s'%(np.median(r),*np.percentile(q,(2.5,97.5)),[f'q{S[i]} {b[i]/a[i]:.2f}' for i in np.where(k)[0] if b[i]/a[i]>1.2]))

    J=np.mean(Z,0);e=(1/(len(Z)*2000))**.5;ja=np.degrees(np.angle(J[0,1]/J[0,0]))/4;jb=np.degrees(np.angle(J[1,1]/J[1,0]));jb=(4*ja*2+W(jb-8*ja))/8
    k=(abs(ja)>=2)&(abs(ja)<=14);print('   days joined first: 2 to 14 a pulse %d, middle %.3f; all %d in, middle %.3f'%(k.sum(),np.median((jb/ja)[k]),len(ja),np.median(jb/ja)))
    for i in range(len(S)):
        L4=abs(J[:,:,i]);faint=L4.min()<5*e
        if faint or S[i] in(130,131,146,125,9) and c=='kingston' or abs(jb[i])-abs(ja[i])>1: print('     q%d turn a pulse at 4, 8: %.1f, %.1f | signal wait4 %.3f pulses4 %.3f wait8 %.3f pulses8 %.3f, error about %.3f%s'%(S[i],ja[i],jb[i],L4[0,0],L4[0,1],L4[1,0],L4[1,1],e,'  CANNOT READ: signal under 5 errors' if faint else ''))
    print('   a lingering cause predicts:',{t:round(pred(t,T),2) for t in(.1,.5,1,2,5,10,100)})
