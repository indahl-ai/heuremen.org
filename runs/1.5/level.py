# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
src=open('~/work/seat/field/first.py').read().split("R={}")[0]; exec(src)
def arm(J,z,n,K,cp):
    p={}
    for md in 'DM':
        v={}
        for b in 'XY':
            ix=[i for i,m in enumerate(J['meta']) if m['arm']==('S' if K==39 else 'C') and m['N']==8 and m['K']==K and m['mode']==md and m['setting']==b*2 and m['copy'] in cp]
            a=np.concatenate([z['fin_%d'%i] for i in ix]); v[b]=(np.array([(1-2.*bits(a,k)).mean() for k in range(n)]),len(a))
        r=np.hypot(v['X'][0],v['Y'][0]); p[md]=(np.degrees(np.arctan2(v['Y'][0],v['X'][0])),r,v['X'][1])
    return w(p['M'][0]-p['D'][0])/8,np.degrees(np.sqrt(sum(1/(p[m][2]*p[m][1]**2) for m in 'DM')))/8
for c in ('fez','kingston','marrakesh'):
    J=json.load(open(A+'control_run/job_ibm_%s.json'%c)); z=np.load(A+'control_run/raw_ibm_%s.npz'%c); S=np.array(J['S']); n=len(S)
    J1=json.load(open(A+'deciding_runs/job_count_ibm_%s.json'%c)); T=turns(J1,np.load(A+'deciding_runs/raw_count_ibm_%s.npz'%c),S,(1,3),None); kc=(3*T[1][0]+w(T[3][0]-3*T[1][0]))/3
    t1,e1=arm(J,z,n,1,(0,1)); t10,e10=arm(J,z,n,10,(0,1)); t39,e39=arm(J,z,n,39,(0,1)); t39=t39+45*np.round((kc-t39)/45); a,ea=arm(J,z,n,1,(0,)); b,eb=arm(J,z,n,1,(1,))
    pick=(np.abs(a)>3*ea)&(np.abs(a)>1); print('\n%s: %d names past 3 errors and 1 degree in copy 0 with q0 alone lit'%(c,pick.sum()))
    for j in np.argsort(-np.abs(a)*pick)[:pick.sum()]: print('  q%-3d q0 alone %+.1f (copies %+.1f %+.1f, err %.1f) | 10 lit %+.1f | 39 lit %+.1f (err %.1f)%s'%(S[j],t1[j],a[j],b[j],e1[j],t10[j],t39[j],e39[j],'' if abs(t1[j])>3*e1[j] and np.sign(a[j])==np.sign(b[j]) else '  copies split'))
    for lab,t in (('q0 alone',t1),('10 lit',t10),('39 lit',t39)):
        print('  %-8s all %d names added with sign %+.0f deg a flash, middle %+.2f, a lit qubit\'s share %+.1f'%(lab,n,np.nansum(t),np.nanmedian(t),np.nansum(t)/{'q0 alone':1,'10 lit':10,'39 lit':39}[lab]))
