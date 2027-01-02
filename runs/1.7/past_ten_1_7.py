# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
K=os.path.expanduser('~/repo/the_show/runs/2026-10-31-keystone/')
for c in('kingston','marrakesh'):
    S,H=control(c); D={N:angle(H,N) for N in(2,4,8)}; k,m,e,h=fit(D); one=D[8][0]/8; nm=lambda v,i:', '.join('q%d %.1f'%(S[j],-v[j]) for j in i); o=lambda v:[j for j in np.argsort(-abs(v)) if abs(v[j])>10]
    print('\n%s, 21 October: together %d of %d past 10, eight alone %d'%(c,len(o(k)),len(S),len(o(one)))); print('   together:',nm(k,o(k))); print('   only once the circles are back:',nm(k,[j for j in o(k) if abs(one[j])<=10]),'| only at eight alone:',nm(one,[j for j in o(one) if abs(k[j])<=10])); print('   not clear (error over 2, or misfit over 12):',', '.join('q%d error %.1f misfit %.1f'%(S[j],e[j],m[j]) for j in o(k) if e[j]>2 or m[j]>12))
    j=json.load(open(K+'job_keystone_ibm_%s.json'%c)); assert j['S']==S; keys=[tuple(x) for x in j['keys']]; z={x:np.load(K+'raw_keystone_ibm_%s_%s.npz'%(c,x)) for x in 'AB'}; r={}
    for a in 'MD':
        for s in 'XY': b=np.concatenate([np.unpackbits(z[x]['fin_%d'%keys.index(('S',a,s))].astype(np.uint8),axis=1)[:,::-1][:,:len(S)] for x in 'AB']); r[a,s]=1-2*b.mean(0); n=len(b)
    t,er=angle({(a,8):(r[a,'X']+1j*r[a,'Y'],n) for a in 'MD'},8); q=t/8; er=er/8
    for w,lab in((1.,'as large as 21 October'),(.64,'0.64 of it, the drop in finding 2.23')):
        u=(t+360*np.round((8*w*k-t)/360))/8; print('%s, 31 October: eight alone %d of %d past 10; circle nearest %s: %d | added: %s | gone: %s | faint, error over 2: %s'%(c,len(o(q)),len(S),lab,len(o(u)),nm(u,[i for i in o(u) if abs(q[i])<=10]),nm(q,[i for i in o(q) if abs(u[i])<=10]),', '.join('q%d'%S[i] for i in o(u) if er[i]>2)))
