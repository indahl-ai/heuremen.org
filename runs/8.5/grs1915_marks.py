# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); g = {'__file__': H + '/grs1915_dips.py', '__name__': 'x'}; exec(open(H + '/grs1915_dips.py').read(), g); light = lambda o: g['light'](o)[0]; q = {'__file__': H + '/grs1915_fetch.py', '__name__': 'x'}; exec(open(H + '/grs1915_fetch.py').read(), q); T = q['dips'](); M = q['match']()
def rng(x,w):
    p=np.lib.stride_tricks.sliding_window_view(np.pad(x,w//2,constant_values=np.nan),w); return np.nanmax(p,1)[:len(x)]-np.nanmin(p,1)[:len(x)]
if __name__=='__main__':
    ALL=[]
    for day,v in M.items():
        for q_ in v:
            o=q_[0]; F=light(o); L=np.log(F); m=np.full(len(F),np.nan);
            for i in range(len(F)): w=L[max(0,i-1):i+2]; m[i]=np.nanmedian(w) if np.isfinite(w).any() else np.nan
            V=rng(m,10); quiet=(V<.45)&np.isfinite(m); runs=[]; i=0
            while i<len(F):
                if quiet[i]:
                    j=i
                    while j+1<len(F) and (quiet[j+1] or not np.isfinite(m[j+1])) and not (np.isnan(m[j+1:j+60]).all() and j+60<len(F)): j+=1
                    runs.append((i,j)); i=j+1
                else: i+=1
            out=[]
            for a,b in runs:
                if b-a<50: continue
                seg=m[a:b+1];
                if np.nanmin(seg)>np.log(2600) : continue
                e=b+np.nanargmax(np.nan_to_num(F[b:b+25],nan=0)) if b+25<len(F) else b; cut0=not np.isfinite(m[max(0,a-8):a]).any() or a<8; cut1=not np.isfinite(m[b+1:b+20]).any()
                out.append((a,e,e-a,'cut at start' if cut0 else '','cut at end' if cut1 else '',int(np.exp(np.nanmin(seg)))))
            ALL+=[(o,)+x for x in out]
            print('%.3f %s table: %s'%(day,o,', '.join(('>' if d['limit'] else '')+'%.0f'%d['sec'] for d in T if d['day']==day))); print('    '+' | '.join('%d-%d = %d %s%s min %d'%x for x in out if x[2]>60))

    D = [d for d in g['DIPS'] if d[0] and not d[4] or d[0] == 32]; P = {d['n']: d['sec'] for d in T}; off = []
    for n, o, a, b, c in D: x = min((w for w in ALL if w[0] == o), key=lambda w: abs(w[2] - b)); off.append((abs(x[3] - P[n]), n, x[3], P[n]))
    k = lambda lo, hi: [w for w in off if lo <= w[0] < hi]; print('\n%d printed full lengths: mine within 6 s on %d, 6 to 27 s off on %d, further off on %d: %s' % (len(off), len(k(0, 6.5)), len(k(6.5, 27)), len(k(27, 9e9)), ', '.join('dip %d mine %d theirs %d' % (w[1], w[2], w[3]) for w in sorted(k(27, 9e9), key=lambda w: w[1]))))
