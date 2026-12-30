# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import io, os, re, tarfile
import warnings
import numpy as np
warnings.filterwarnings('ignore', 'Mean of empty slice')
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/ah37/'
def num(c):
    c = c.replace('\\,', ''); v = re.search(r'(?<![_^{+\-\d.])\d+\.?\d*', c); lo, hi = re.search(r'_\{?-?\s*(\d+\.?\d*)', c), re.search(r'\^\{?\+?\s*(\d+\.?\d*)', c); pm = re.search(r'\\pm\s*(\d+\.?\d*)', c); g = lambda m: float(m[1]) if m else (float(pm[1]) if pm else np.nan)
    return (float(v[0]) if v else np.nan, g(lo), g(hi))
def tables():
    s = re.sub(r'(?m)(?<!\\)%.*$', '', tarfile.open(fileobj=io.BytesIO(open(D + '1912.07625/1912.07625.src', 'rb').read())).extractfile('paper.tex').read().decode('latin-1')); cap = None; out = []
    for t in re.findall(r'\\begin\{table\*\}.*?\\end\{table\*\}', s, re.S):
        c = re.search(r'\\caption\{((?:[^{}]|\{[^{}]*\})*)\}', t)[1].strip(); cap = cap if c == 'continued' else c; tel = 'NICER' if 'NICER' in cap else 'XRT' if 'XRT' in cap else '?'; kind = None
        for l in re.split(r'\\\\', t[t.index('\\hline'):]):
            q = re.search(r'(QPO\d|BLN1)', l); kind = q[1] if q and 'multicolumn' in l else kind; c = [z.strip() for z in re.sub(r'\\(?:hline|noalign\{\\smallskip\}|smallskip)', '', l).split('&')]
            if re.fullmatch(r'\d+(\.\d+)?', c[0]): out.append((cap[:60], tel, kind or 'other', 58188 + float(c[0]), [num(z) for z in c[1:]]))
    return out

FB = np.geomspace(1 / 256, 16, 601)
def days(tel):
    out = {}
    for cap, t, kind, day, c in tables():
        if t != tel: continue
        if 'noise components' in cap or 'BLN components' in cap:
            for i in (0, 2): out.setdefault(day, []).append((0., 0., c[i][0], np.nanmean(c[i][1:]), c[i + 1][0], np.nanmean(c[i + 1][1:]))) if len(c) > i + 1 and np.isfinite(c[i][0]) and np.isfinite(c[i + 1][0]) else None
            if len(c) > 6 and np.isfinite(c[4][0]) and np.isfinite(c[5][0]) and np.isfinite(c[6][0]): v, q = c[4][0], max(c[6][0], 1e-3); hw = v / np.sqrt(1 + 4 * q * q); out[day].append((2 * q * hw, np.nanmean(c[4][1:]), hw, 0., c[5][0], np.nanmean(c[5][1:])))
        else: out.setdefault(day, []).append((c[0][0], np.nanmean(c[0][1:]), c[1][0], np.nanmean(c[1][1:]), c[2][0], np.nanmean(c[2][1:])))
    return out
def half(h, f=FB, shares=(.5, .25, .75)):
    P = sum(s * s * (np.arctan((f - c) / w) + np.arctan((f + c) / w)) / np.pi for c, w, s in h); P = P - P[0]; return [float(np.exp(np.interp(a * P[-1], P, np.log(f)))) for a in shares]
def track(tel, seed=1, n=400):
    g = np.random.default_rng(seed); out = []
    for d, h in sorted(days(tel).items()):
        h = np.array([x for x in h if x[2] > 0 and x[4] > 0], float)
        if not len(h): continue
        e = np.nan_to_num(h[:, [1, 3, 5]], nan=.3 * h[:, 2:3].mean()); v = h[:, [0, 2, 4]]; q = [half(np.column_stack([np.abs(v[:, 0] + e[:, 0] * g.normal(size=len(v))), np.maximum(v[:, 1] + e[:, 1] * g.normal(size=len(v)), .05 * v[:, 1]), np.maximum(v[:, 2] + e[:, 2] * g.normal(size=len(v)), 0) + 1e-6]))[0] for _ in range(n)]; out.append((d, *half(v), np.std(np.log10(q)), len(v)))
    return np.array(out)
if __name__ == '__main__':
    T = tables(); w = open(D + 'pitch.tsv', 'w'); w.write('table\ttelescope\tkind\tmjd\tpitch\tpitch_lo\tpitch_hi\twidth\tcount\tsignificance\n')
    for cap, tel, kind, day, c in T:
        r = 'QPOs of the PDS' in cap or 'QPO' in cap; w.write('%s\t%s\t%s\t%.2f\t%.5g\t%.4g\t%.4g\t%.5g\t%.4g\t%.4g\n' % (cap, tel, kind if r else 'noise1', day, *c[0], c[1][0] if r else np.nan, c[3][0] if r and len(c) > 3 else np.nan, c[4][0] if r and len(c) > 4 else np.nan))
    w.close(); w = open(D + 'half.tsv', 'w'); w.write('telescope\tmjd\thalf_power_pitch\tquarter\tthree_quarters\terror_log10\thumps\n'); w.write(''.join('%s\t%.2f\t%.5g\t%.5g\t%.5g\t%.3f\t%d\n' % (tel, *r) for tel in ('NICER', 'XRT') for r in track(tel))); w.close(); R = [l.split('\t') for l in open(D + 'pitch.tsv').read().split('\n')[1:] if l]; print(len(R), 'rows')
    for tel in ('NICER', 'XRT'):
        for k in ('QPO1', 'QPO2', 'QPO3', 'noise1'):
            q = [r for r in R if r[1] == tel and r[2] == k and float(r[3]) < 58460]; print('\n%s %s, %d rows to MJD 58460: day pitch(+-) count' % (tel, k, len(q))); print('  ' + ' | '.join('%.1f %.3g(%.2g) %s' % (float(r[3]) - 58188, float(r[4]), (float(r[5]) + float(r[6])) / 2, '' if r[8] == 'nan' else r[8]) for r in q))
