# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, re, shutil, subprocess, sys, tempfile
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.argv = ['x', 'none']
K = {'__file__': H + '/ah37_pitch.py', '__name__': 'x'}; exec(compile(open(H + '/ah37_pitch.py').read(), 'p', 'exec'), K); DAYS = K['days']('NICER')
def half(how):
    L = open(H + '/raw/ah37/half.tsv').read().split('\n'); out = [L[0]]
    for l in L[1:]:
        c = l.split('\t')
        if len(c) > 5 and c[0] == 'NICER' and 58427 <= float(c[1]) < 58444.5:
            if how == 'left out': continue
            d = min(DAYS, key=lambda v: abs(v - float(c[1]))); h = np.array([x for x in DAYS[d] if not (x[0] == 0 and x[4] > .4) and x[2] > 0 and x[4] > 0], float)
            if not len(h): continue
            c[2:5] = ['%.5g' % K['half'](h[:, [0, 2, 4]], K['FB'], (s,))[0] for s in (.5, .25, .75)]; l = '\t'.join(c)
        out.append(l)
    return '\n'.join(out)
def folder(how):
    T = tempfile.mkdtemp(prefix='ah46_drift_'); link = lambda a, b, skip: [os.symlink(a + '/' + n, b + '/' + n) for n in os.listdir(a) if n not in skip]
    link(H, T, ('raw', 'h2')); os.mkdir(T + '/raw'); link(H + '/raw', T + '/raw', ('ah37',)); os.mkdir(T + '/raw/ah37'); link(H + '/raw/ah37', T + '/raw/ah37', ('half.tsv',)); os.mkdir(T + '/h2'); link(H + '/h2', T + '/h2', ('COVERAGE.tsv',)); shutil.copy(H + '/h2/COVERAGE.tsv', T + '/h2/COVERAGE.tsv')
    open(T + '/raw/ah37/half.tsv', 'w').write(open(H + '/raw/ah37/half.tsv').read() if how == 'as filed' else half(how)); return T
def run(T, f): return subprocess.run([sys.executable, '-I', T + '/' + f, 'read'], capture_output=True, text=True, env=dict(os.environ, COVERAGE_TSV=T + '/h2/COVERAGE.tsv', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')).stdout.split('\n')
if __name__ == '__main__':
    for how in ('as filed', 'left out', 'hump taken out'):
        T = folder(how); print('MJD 58427 TO 58444, ' + how.upper()); led, wav, spa = run(T, 'ah46_ledger.py'), run(T, 'ah46_wave.py'), run(T, 'ah46_span.py'); i = next(k for k, l in enumerate(led) if 'J1820+070 2018' in l); print('  ledger: ' + next(l.strip() for l in led[i:] if 'own beats:' in l)[:260])
        for l in spa:
            if 'J1820+070 2018' in l and 'own beats: back over missing' in l and 'line curve' in l: print('  the share that leaves, own beats (as a plain wait, as a leak): ' + l[l.index('leaves'):].strip()[:120])
        own = [l.strip() for l in wav if re.match(r'\s+lag ', l)]; keep = [k for k, l in enumerate(wav) if 'J1820+070 2018' in l and 'in own days' in l]
        for k in keep: print('  wave: ' + wav[k].strip()[:110] + ' || ' + next(l.strip() for l in wav[k:] if re.match(r'\s+lag ', l))[:120])
