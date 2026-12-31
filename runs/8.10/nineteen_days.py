# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, numpy as np
from scipy.stats import rankdata
FIRST = {50381, 50698, 50751, 51342, 51352, 51476}
P = re.compile(r'^(\d{5}) (\S.*?)\s+swing\s+([\d.]+) (\w+)\s*\| (.*?)\s*\| light outside.*?\|\s*(\d+) dips,\s*(\d+) to\s+(\d+) s: lowest ([\d.]+)')
R, none = [], 0
for l in open(sys.argv[1]):
    m = P.match(l)
    if m: R.append((int(m[1]), float(m[3]), m[4], float(m[9]), float(m[8]), m[5]))
    elif re.match(r'^\d{5} .*no dip of 50 s with a beat', l): none += 1
G = np.random.default_rng(1); rho = lambda a, b: np.corrcoef(rankdata(a), rankdata(b))[0, 1]
def odds(a, b, n=40000): q = abs(rho(a, b)); return (1 + sum(abs(rho(G.permutation(a), b)) >= q - 1e-12 for _ in range(n))) / (n + 1)
for d, s, k, low, sec, w in R: print('day %d | radio swing %g (%s: %s) | lowest rate %.2f | longest dip %d s | in the first count: %s' % (d, s, k, w, low, sec, 'yes' if d in FIRST else 'no'))
print('days in the list with no dip to read:', none)
def show(name, S):
    y = [r[1] for r in S]
    if len(set(y)) == 1: print('%s: %d days | the radio is %g on every one, so nothing can be ranked' % (name, len(S), y[0])); return
    a = [-r[3] for r in S]; b = [r[4] for r in S]
    print('%s: %d days | slowdown %.2f, shuffled as strong %.4f | length %.2f, shuffled as strong %.4f' % (name, len(S), rho(a, y), odds(a, y), rho(b, y), odds(b, y)))
def cuts(tag, S):
    show(tag + 'all', S); show(tag + 'outside the first count', [r for r in S if r[0] not in FIRST]); show(tag + 'days with a swing', [r for r in S if r[1] > 0])
    show(tag + 'longest dip under 500 s', [r for r in S if r[4] < 500]); show(tag + 'longest dip 500 to 1,100 s', [r for r in S if 500 <= r[4] <= 1100]); show(tag + 'longest dip over 1,100 s', [r for r in S if r[4] > 1100])
cuts('', R); cuts('without the two one-way drifts, ', [r for r in R if r[2] != 'drift'])
show('with day 50597 (5 to 35 mJy, lowest 2.40, 498 s, end not seen)', R + [(50597, 30., 'range', 2.40, 498., '')])

C = [(r[0], r[1], r[2], 3.03, 712., r[5]) if r[0] == 50371 else r for r in R]
cuts('with the 15 October 1996 dip counted, ', C)

def swap(S): return [(r[0], r[1], r[2], 4.52, r[4], r[5]) if r[0] == 50706 else r for r in S]
cuts('with 15 September 1997 read inside the plotted radio hours, ', swap(R))
cuts('with both of those days changed, ', swap(C))
