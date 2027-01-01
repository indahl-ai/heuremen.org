# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,json,numpy as np
z=np.load(sys.argv[1]); mq=json.load(open(sys.argv[2]))['measured_qubits']; ix={q:i for i,q in enumerate(mq)}; NS=(1,2,3,4,6,8)
W={7:[6,16],22:[13,21,23,31],27:[18,28,36],57:[48,56,58,66],62:[53,61,71],72:[63,73,81],104:[95,103,105]}
B=lambda a,n,h: z[json.dumps(['tone',a,n,h])].astype(float); P=np.linspace(-1,2,301)
def run(L,arm,base,leave=None):
    ll=np.zeros(len(P))
    for q in W[L]:
        if q==leave: continue
        for n in NS:
            for h in 'XY':
                b=B(base,n,h); s=b[:,ix[L]]; f=b[s==0][:,ix[q]].mean(); o=b[:,ix[q]].mean(); d=B(arm,n,h)[:,ix[q]]
                m=np.clip(o+P*(f-o),1e-3,1-1e-3); var=m*(1-m)*(1/len(d)+1/len(b))+P**2*f*(1-f)/max((s==0).sum(),1); ll-=.5*(d.mean()-m)**2/var+.5*np.log(var)
    w=np.exp(ll-ll.max()); c=np.cumsum(w)/w.sum(); return P[ll.argmax()],P[np.searchsorted(c,.025)],P[min(300,np.searchsorted(c,.975))]
def vec(a,n,q): return complex(1-2*B(a,n,'X')[:,ix[q]].mean(),-(1-2*B(a,n,'Y')[:,ix[q]].mean()))
def slope(v,q): ph=np.array([np.degrees(np.angle(v(n,q)*np.conj(vec('OFF',n,q)))) for n in NS]); return (np.array(NS)*ph).sum()/(np.array(NS)**2).sum()
one=lambda a,n,L: np.mean([B(a,n,h)[:,ix[L]].mean() for h in 'XY'])
f=lambda r:'%.2f (%.2f to %.2f)'%r
for L in W:
    print(f"q{L}: moved against no pulse {f(run(L,'DET','OFF'))}; against the repeat {f(run(L,'DET','OFF2'))}; repeat against no pulse, should be 0, {f(run(L,'OFF2','OFF'))}; leaving out",', '.join(f"q{q} {run(L,'DET','OFF',q)[0]:.2f}" for q in W[L]))
rows=[]
for L in W:
    for q in W[L]:
        def g(n,q):
            e=max(0,1-one('ON',n,L)/np.mean([one(x,n,L) for x in('OFF','OFF2')])); v=[]
            for h in 'XY': s=np.concatenate([B('OFF',n,h),B('OFF2',n,h)]); v.append((1-2*s[s[:,ix[L]]==0][:,ix[q]]).mean())
            return (1-e)*vec('OFF',n,q)+e*complex(v[0],-v[1])
        rows.append((slope(lambda n,q:vec('ON',n,q),q),slope(g,q)))
r=np.abs(rows); print('next-door neighbors %d; size of the turn a pulse, pulse on the readout frequency: middle %.2f; from the extra falls alone: middle %.2f, largest %.2f; larger than the falls alone on %d'%(len(r),*np.median(r,0),r[:,1].max(),(r[:,0]>r[:,1]).sum()))
print('pulsed qubits reading excited at six pulses: on %.2f, none %.2f, moved %.2f'%tuple(np.mean([one(a,6,L) for L in W]) for a in('ON','OFF','DET')))
