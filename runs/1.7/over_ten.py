# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
K=os.path.expanduser('~/repo/the_show/runs/2026-10-31-keystone/')
for c in ('ibm_kingston','ibm_marrakesh'):
    j=json.load(open(K+'job_keystone_%s.json'%c)); S=j['S']; keys=[tuple(k) for k in j['keys']]; z={h:np.load(K+'raw_keystone_%s_%s.npz'%(c,h)) for h in 'AB'}; T={}
    for nm,hs in (('both jobs together','AB'),('first job','A'),('second job','B')):
        r={}
        for m in 'MD':
            for s in 'XY': b=np.concatenate([bits(z[h]['fin_%d'%keys.index(('S',m,s))],len(S)) for h in hs]); r[m,8,s]=(1-2*b.mean(0),len(b))
        t,e=turn(r,8); T[nm]=t/8,e/8; print('%s, %s: %d of %d turn more than 10 degrees a pulse, largest %.1f, %d shots in each arm'%(c,nm,(abs(t/8)>10).sum(),len(S),abs(t/8).max(),r['M',8,'X'][1]))
    t,e=T['both jobs together']; w=np.sign(np.median(t)); i=[i for i in np.argsort(-abs(t)) if abs(t[i])>9]
    print('   the usual way counts as plus. Eight pulses read a turn only up to 22.5 degrees a pulse, so a larger one shows up as a smaller one the other way'); print('   '+', '.join('q%d %+.1f (%.1f)'%(S[k],w*t[k],e[k]) for k in i))
