# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); N = {'__file__': H + '/nodrop.py', '__name__': 'x'}; exec(compile(open(H + '/nodrop.py').read(), 'nodrop.py', 'exec'), N)
def fall_days(name, back, stop, xt, rt, ry, unit, say=print):
    last = lambda t: t[np.searchsorted(t, stop, 'right') - 1]; xt, rt = np.sort(xt), np.asarray(rt); end = min(last(np.sort(rt)), last(xt)); row = ['MJD %.3f (#%d)' % (t, i) for i, t in enumerate(rt)]; past = {r: '%.3g %s' % (10 ** y, unit) for r, t, y in zip(row, rt, ry) if t > end}
    N['ledger']('%s, readings of the wave on its fall' % name, row, [r for r in row if r not in past], {'after the last X-ray day (day %.1f), no line to set it against' % (end - back): past} if past else {}, say=say); return float(end - back)
