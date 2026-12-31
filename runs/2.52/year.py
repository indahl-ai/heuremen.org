# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

"""Finding 2.52: the length of the year from Borexino's solar neutrino counts.

1. Open Borexino's page for the paper (arXiv:2204.07029):
   https://borex.lngs.infn.it/papers/articles/earths-orbital-parameters-from-solar-neutrinos/
2. Under Open Data, download the text file for Figure 4 (Eccentricity_Data_Fig4.txt).
   Its columns are day, rate, error of the rate, and the team's drift curve (trend).
3. Run:  python3 year.py Eccentricity_Data_Fig4.txt      (needs numpy)

The drift curve is taken off the rate, then a yearly wave of free size, timing and period
is fitted by weighted least squares, with and without a constant level. Every row is used.
The best period is the one with the lowest misfit (chi-square). The range beside it is where
the misfit stays within 1 of the lowest, about 68 percent. The halves split at day 1650.
This fit was defined after the data were public.
"""
import sys
import numpy as np

if len(sys.argv) != 2:
    sys.exit(__doc__)
t, rate, err, trend = np.loadtxt(sys.argv[1]).T
y, w = rate - trend, 1 / err
periods = np.arange(300, 440, .1)

def fit(p, q, level):
    a = np.c_[np.cos(2*np.pi*t/p), np.sin(2*np.pi*t/p)]
    if level:
        a = np.c_[a, np.ones(len(t))]
    a = a[q]
    b = np.linalg.lstsq(a*w[q][:, None], y[q]*w[q], rcond=None)[0]
    return np.sum(((y[q] - a@b)*w[q])**2), b

print('rows read:', len(t))
for name, q in (('all', t > 0), ('first half', t < 1650), ('second half', t >= 1650)):
    for level in (0, 1):
        x = np.array([fit(p, q, level)[0] for p in periods])
        i = x.argmin()
        ok = periods[x < x[i] + 1]
        b = fit(periods[i], q, level)[1]
        print(f"{name:12s} {'with' if level else 'no  '} level | {q.sum():3d} rows | period {periods[i]:.1f} days "
              f"({ok[0]:.1f} to {ok[-1]:.1f}) | wave {np.hypot(b[0], b[1]):.2f} counts a day per 100 tonnes | misfit per row {x[i]/q.sum():.2f}")
