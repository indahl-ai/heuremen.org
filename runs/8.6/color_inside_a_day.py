# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import csv, sys, datetime, numpy as np
from scipy.stats import rankdata
R = list(csv.DictReader(open(sys.argv[1]), delimiter='\t')); f = lambda r, k: float(r[k]) if r[k] else np.nan
D, X, Y = (np.array([f(r, k) for r in R]) for k in ('day', 'lowest_beat', 'hard_share_lowest_beat')); yes = np.array([r['read'] == 'yes' for r in R]); weak = np.array([r['read'] == 'no beat stands in it' for r in R])
def rho(a, b):
    a, b = rankdata(a), rankdata(b); return float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else np.nan
date = lambda d: (datetime.date(1858, 11, 17) + datetime.timedelta(int(d))).strftime('%-d %B %Y')
def run(name, k, least):
    g = k & np.isfinite(X) & np.isfinite(Y); v = {}; one = sum((g & (D == i)).sum() == 1 for i in np.unique(D[g]))
    for i in np.unique(D[g]):
        h = g & (D == i)
        if h.sum() >= least and np.isfinite(rho(X[h], Y[h])): v[i] = rho(X[h], Y[h])
    a = np.array(list(v.values())); m = []
    for s in (1, 2):
        z = np.random.default_rng(s); m.append(max(np.mean([rho(X[g & (D == i)], z.permutation(Y[g & (D == i)])) < 0 for i in v]) for _ in range(500)))
    print('%s, days with %d or more (%d more days have only one): %d days; harder when slower on %d, softer when slower on %d, level on %d; middle link %.2f; dealing the colors again gives at most %.2f and %.2f of days' % (name, least, one, len(a), (a < 0).sum(), (a > 0).sum(), (a == 0).sum(), np.median(a), *m)); return v
for least in (2, 5):
    v = run('Stretches with a clear beat', yes, least); run('Every stretch', np.ones(len(D), bool), least); run('Only the stretches where no beat stands', weak, least)
big = [d for d in v if X[yes & (D == d)].max() / X[yes & (D == d)].min() >= 1.5]
print('Of the days with 5 or more, days whose lowest beat moved 1.5 times or more: %d, harder when slower on %d; the others: %s' % (len(big), sum(v[d] < 0 for d in big), ', '.join(date(d) for d in big if v[d] >= 0)))
print('Days with 5 or more that go the other way (clear beat): ' + '; '.join('%s %.2f' % (date(d), v[d]) for d in sorted(v) if v[d] >= 0))
