# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""GX 339-4, THE FINAL READER, INFRARED ONLY (plan GX339_TWO_FOR_ONE_PLAN.md). Same grid, same leveling and same scoring code as the worlds that set its bar (gx_worlds5.py's layout, scoring in gx_worlds3.py).
The unused optical minutes are HELD for a better reader: this file has no path that reads them, and it stops if anything tries to open their counts.
`made-up` opens no real light: it feeds made-up light through this file's own path and checks the scores come out the same as in the worlds.
`rehearse` writes one made-up night to a file with the real file's own names and types, and sends it through the same function the real read uses, from the file to the printout.
`read PASSHASH` needs GX339_PASS.txt, written by the second reader and never by the maker: one line a file, `sha256  path`, for the plan and every file listed in NEEDS. Refused if a line is missing or any file has changed. Won't run once its printout exists."""
import sys, os, json, hashlib, tempfile
HERE=os.path.dirname(os.path.abspath(__file__))+'/'; HOLES=os.path.expanduser('~/repo/DISCO/holes/'); PLAN=HOLES+'GX339_TWO_FOR_ONE_PLAN.md'; PASS=HERE+'GX339_PASS.txt'; OUT=HERE+'gx_read_out.txt'
NEEDS=[PLAN,HOLES+'shut_runs.py',HOLES+'shut_runs.txt']+[HERE+f for f in ('gx_read.py','gx_worlds.py','gx_worlds2.py','gx_worlds3.py','gx_worlds5.py','bars.json','data/ir_marks.npz','data/ir_half_seconds.npz')]
full=lambda f: hashlib.sha256(open(f,'rb').read()).hexdigest()
def passed(h):
    None
    if not os.path.exists(PASS): return 'refused: no pass file'
    if full(PASS)[:16]!=h: return 'refused: not the pass file named'
    P={}
    for l in open(PASS):
        if l.strip() and l[0]!='#': k,f=l.split(None,1); P[os.path.realpath(os.path.expanduser(f.strip()))]=k
    for f in NEEDS:
        k=P.get(os.path.realpath(f))
        if k is None: return 'refused: the pass file has no line for '+f
        if len(k)!=64 or full(f)!=k: return 'refused: changed since it was passed, '+f
    if os.path.exists(OUT) and os.path.getsize(OUT)>0: return 'refused: its printout exists'
if __name__=='__main__' and sys.argv[1:] not in (['made-up'],['rehearse']):
    why=passed(sys.argv[2]) if len(sys.argv)==3 and sys.argv[1]=='read' else 'refused: use made-up, or read PASSHASH'
    if why: sys.exit(why)
sys.dont_write_bytecode=True; sys.pycache_prefix=tempfile.mkdtemp()
sys.path[:0]=[HERE]; sys.path.append(HOLES)
import shut_runs
def held(ev,a):
    if ev=='open' and isinstance(a[0],(str,bytes,os.PathLike)):
        p=os.path.realpath(os.fsdecode(a[0]))
        if p.endswith('gx_half_seconds.npz') or '/data/xmm/' in p: raise PermissionError('HELD, not opened: the unused optical minutes, '+p)
if __name__=='__main__': sys.addaudithook(held)
import numpy as np, gx_worlds as G, gx_worlds3 as T, gx_worlds5 as I
MOVES=(('as loaded',0,None),('X-rays 1 s late',2,None),('X-rays 1 s early',-2,None),('X-rays half a second late',1,None))
def one(L,okl,X,okx,pc,k=0,only=None):
    None
    if k: X,okx=np.roll(X,k),np.roll(okx,k)
    p=np.where(okl&okx,pc,-1); m=p>=0
    def lev(y):
        o=np.zeros(y.size)
        for q in np.unique(p[m]): w=p==q; o[w]=y[w]/y[w].mean()-1
        return o
    a,b=T.score(lev(X),lev(L),m)[:2]; return a,b,m.sum()*.5
def word(a,b,B):
    if a>B['bar'] and b>B['bar']: return 'TIED TO BOTH'
    if a>B['bar']: return 'TWO FOR ONE'
    if b>B['bar']: return 'IN STEP'
    return "CAN'T TELL"
MISS="CAN'T TELL: we looked and it didn't show"
def infrared(z,star='ir',xkey='x'):
    n=I.n; k=len(z['t']); f=lambda v: np.r_[v,np.zeros(n-k,v.dtype)]; return f(z[star]),f(z['okl']),f(z[xkey]),f(z['okx']),np.where(np.arange(n)<k,0,-1)
def show(tag,A,B):
    W,R=[],[]
    for nm,k,_ in MOVES: a,b,s=one(*A,k); w=word(a,b,B); W.append(w); R.append('  %-34s %-26s two for one %+6.2f | in step %+6.2f | %5.0f s shared | bar %.2f | %s'%(tag,nm,a,b,s,B['bar'],w))
    if len(set(W))>1: w="CAN'T TELL: the clock moves change it (%s)"%', '.join(sorted(set(W)))
    else: w=MISS if W[0]=="CAN'T TELL" else W[0]
    return w,W[0],R+['  %-34s THE WORD: %s'%(tag,w)]
def report(z,B):
    None
    S={}
    for side,key in (('with','x'),('without','x_nocenter')): S[side]=show('GX 339-4',infrared(z,'ir',key),B),show('faint star, must give nothing',infrared(z,'faint',key),B)
    g,f=S['with']; w=g[0]
    if f[1]!="CAN'T TELL" and w not in (MISS,) and not w.startswith("CAN'T"): w="CAN'T TELL: the faint star crosses the bar too (the star read %s)"%w
    o=['THIS READ CAN\'T COUNT AGAINST OURS, SO A HIT IS A LEAD AND NEVER A WIN. The X-rays that gave the idea are the ones read here.','THE WORD, infrared: '+w]
    if S['without'][0][0]!=g[0]: o[1:1]=['THE TWO X-RAY VERSIONS DISAGREE: with the center column %s; without it %s'%(g[0],S['without'][0][0])]
    if 'TIED TO BOTH' in w: o.append('A shared bump or a lopsided low beat can give this word too, so it can\'t stand alone.')
    for side in S: o+=['','X-rays %s the center column%s'%(side,' (this one gives the word)' if side=='with' else '')]+S[side][0][2]+S[side][1][2]
    return o+['','HELD, not opened: V 1, V 2, U 1, U 4, U 5 and the rest of U 1, for a better reader.','ROWS: 1 night on file = 1 read + 0 kept apart; the faint star is a check, not a row.']
def go(path,tag,B):
    None
    import scipy; z=np.load(path); k=len(z['t']); assert all(len(z[q])==k for q in ('ir','faint','okl','okx','x','x_nocenter')) and k<=I.n
    print(__doc__); print('%s | Python %s, numpy %s, scipy %s'%(tag,sys.version.split()[0],np.__version__,scipy.__version__)); print('\n'.join(report(z,B)))
if __name__=='__main__':
    B=json.load(open(HERE+'bars.json'))['infrared']
    if sys.argv[1]=='made-up':
        bad=0; z=np.load(HERE+'data/ir_marks.npz'); k=len(z['t'])
        for s,w in enumerate(('TWO FOR ONE','IN STEP','TIED TO BOTH','SEPARATE')):
            X,c=I.make(np.random.default_rng(s),w,6.,1.,0.,0.); a0,b0=T.score(I.lev(1+X),I.lev(c),I.M)[:2]; X2,c2=I.make(np.random.default_rng(100+s),'SEPARATE',6.,1.,0.,0.); x=np.where(z['okx'],500*(1+X[:k]),0); d=dict(t=z['t'],okl=z['okl'],okx=z['okx'],ir=np.where(z['okl'],c[:k],0),faint=np.where(z['okl'],c2[:k],0),x=x,x_nocenter=x)
            a,b,s_=one(*infrared(d)); bad=max(bad,abs(a-a0),abs(b-b0)); print('MADE-UP %-13s worlds %+.4f %+.4f | this reader %+.4f %+.4f | %.0f s'%(w,a0,b0,a,b,s_)); print('\n'.join('    '+l for l in report(d,B)[:3]))
        try: open(HERE+'data/gx_half_seconds.npz','rb'); shut=False
        except PermissionError as e: shut=True; print(e)
        used={os.path.realpath(m.__file__) for m in list(sys.modules.values()) if getattr(m,'__file__',None) and (m.__file__.startswith(HERE) or m.__file__.startswith(HOLES))}; miss=used-{os.path.realpath(f) for f in NEEDS}
        print('biggest difference %.1e | optical counts shut: %s | scripts used but not on the pass list: %s'%(bad,shut,sorted(miss) or 'none')); sys.exit(0 if bad<1e-9 and shut and not miss else 1)
    if sys.argv[1]=='rehearse':
        z=np.load(HERE+'data/ir_marks.npz'); k=len(z['t']); g=np.random.default_rng(2026); X,c=I.make(g,'TWO FOR ONE',6.,1.,0.,1.5); f=I.make(g,'NO BEAT IN LIGHT',6.,1.,0.,0.)[1]; x=np.where(z['okx'],497.57*(1+X[:k]),0.); y=np.where(z['okx'],357.24*(1+X[:k]+.02*g.normal(size=k)),0.); path=os.path.join(tempfile.mkdtemp(),'made_up_night.npz')
        np.savez(path,t=z['t'],ir=np.where(z['okl'],c[:k],0.),faint=np.where(z['okl'],f[:k],0.),okl=z['okl'],okx=z['okx'],x=x,x_nocenter=y); go(path,'REHEARSAL ON A MADE-UP NIGHT, a two-for-one tie slipping 1.5 radians. Not real light',B); sys.exit()
    go(HERE+'data/ir_half_seconds.npz','pass file '+sys.argv[2],B)
