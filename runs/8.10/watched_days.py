# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, numpy as np
from scipy.stats import rankdata
FIRST = {50381, 50698, 50751, 51342, 51352, 51476}; HOURS = (50371, 50381, 50401, 50698, 50706, 51342); RULE = (50751, 51352, 51476)
P = re.compile(r'^(\d{5}) (\S.*?)\s+swing\s+([\d.]+) (\w+)\s*\| (.*?)\s*\| light outside.*?\|\s*(\d+) dips,\s*(\d+) to\s+(\d+) s: lowest ([\d.]+)')
R = [(int(m[1]), float(m[3]), float(m[9]), float(m[8])) for m in map(P.match, open(sys.argv[1])) if m]; assert len(R) == 19
try: import pypdf; TX = [p.extract_text() for p in pypdf.PdfReader(sys.argv[3]).pages]
except ImportError: import pymupdf; TX = [p.get_text() for p in pymupdf.open(sys.argv[3])]
T5 = re.sub(r'\s+', ' ', TX[4]); assert re.search(r'radio coverage during the following hour', T5); print('rule, arXiv:1005.3304 page 5: "radio coverage during the following hour"')
L, day = [], None; body = TX[5][TX[5].index('Index'):TX[5].index('4.3.')]
for m in re.finditer(r'(\d{5}\.\d{3})|PCA\s+(>?)\s*(\d+)', body):
    if m[1]: day = float(m[1])
    else: L.append((day, float(m[3]), m[2] == '>'))
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[2]) if not l.startswith('#')]; F = [dict(zip(rows[0], r)) for r in rows[1:]]
NEW = {}
for d in RULE:
    got = []
    here = [q for q in L if d <= q[0] < d + (1.3 if d == 51352 else 1)]; own = {at: min((r for r in F if float(r['start']) >= at - .001), key=lambda r: float(r['start']))['pointing'] for at, _, _ in here}
    pairs = sorted((abs(float(r['length_s']) - q[1]), i, j) for i, q in enumerate(here) for j, r in enumerate(F) if r['pointing'] == own[q[0]] and float(r['length_s']) >= 300 and float(r['start']) < d + 1.3); done = {}
    for gap, i, j in pairs:
        if i not in done and j not in done.values(): done[i] = j
    for i, (at, sec, more) in enumerate(here):
        if i not in done: print('  %d printed %s%d s: no dip of ours left' % (d, '>' if more else '', sec)); continue
        b = F[done[i]]; got.append(b); print('  %d printed %s%d s, pointing from %.3f: ours %s s at %.4f, lowest %s, %+d s' % (d, '>' if more else '', sec, at, b['length_s'], float(b['start']), b['lowest_pitch'], float(b['length_s']) - sec))
    NEW[d] = (min(float(r['lowest_pitch']) for r in got), max(float(r['length_s']) for r in got))
rho = lambda a, b: np.corrcoef(rankdata(a), rankdata(b))[0, 1]
def odds(a, b, seed, n=40000): G = np.random.default_rng(seed); q = abs(rho(a, b)); return (1 + sum(abs(rho(G.permutation(a), b)) >= q - 1e-12 for _ in range(n))) / (n + 1)
def show(name, S): y = [r[1] for r in S]; a = [-r[2] for r in S]; b = [r[3] for r in S]; print('%-46s %2d days | slowdown %5.2f, shuffled as strong %.4f and %.4f | length %5.2f, shuffled as strong %.4f and %.4f' % (name, len(S), rho(a, y), odds(a, y, 1), odds(a, y, 2), rho(b, y), odds(b, y, 1), odds(b, y, 2)))
Q = [(r[0], r[1], 4.52, r[3]) if r[0] == 50706 else (r[0], r[1], *NEW[r[0]]) if r[0] in NEW else r for r in R]; NINE = HOURS + RULE
for r, q in zip(R, Q): print('day %d | swing %3g | as filed: lowest %.2f, longest %4d s | listed: %s | radio on: %s' % (*r, 'same' if r == q else 'lowest %.2f, longest %d s' % q[2:], 'by hours' if r[0] in HOURS else 'by the rule' if r[0] in RULE else 'not known'))
for tag, S in (('as filed, ', R), ('listed dips, ', Q)):
    show(tag + 'six days by hours', [r for r in S if r[0] in HOURS]); show(tag + 'nine days', [r for r in S if r[0] in NINE]); show(tag + 'the other ten', [r for r in S if r[0] not in NINE]); show(tag + 'all', S); show(tag + '13 new days', [r for r in S if r[0] not in FIRST])
print('one day left out of the nine: as filed, then listed (slowdown, length)')
for d in NINE: print('  without %d | %5.2f %5.2f | %5.2f %5.2f' % (d, *[v for S in (R, Q) for K in [[r for r in S if r[0] in NINE and r[0] != d]] for v in (rho([-r[2] for r in K], [r[1] for r in K]), rho([r[3] for r in K], [r[1] for r in K]))]))
