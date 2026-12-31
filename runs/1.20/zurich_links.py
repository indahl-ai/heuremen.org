# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import statistics as st
D = [f'D{i}' for i in range(1, 10)]; X = ['X1', 'X2', 'X3', 'X4']; Z = ['Z1', 'Z2', 'Z3', 'Z4']
turn = {'Z1': '.5 .1 2 .1 .2 .4 .1 .6 .1 .4 .3 .2 .3', 'Z2': '.3 .5 .2 .2 .5 .2 .3 1.1 .4 .3 .1 .1 .3',
        'Z3': '.3 .4 .3 .2 .4 .4 .3 .3 1.8 4.2 .3 .1 .4', 'Z4': '.5 .5 .3 .2 .2 .3 1.3 .2 .2 .3 .3 .3 .3',
        'X1': '2.7 .4 .3 .3 .1 .3 .2 .4 .5 .1 .2 .3 .4', 'X2': '.4 13.4 .2 .1 .3 .6 .3 .3 .3 .3 .4 .3 .3',
        'X3': '.1 .3 .5 .4 .3 .3 .4 .4 1.3 .2 .4 2.1 .2', 'X4': '.2 .2 .2 .2 .3 .2 .4 .2 .5 .2 .3 .4 .3'}
wired = dict(Z1='14', Z2='4578', Z3='2356', Z4='69', X1='23', X2='1245', X3='5689', X4='78')
E = {}
for a, ds in wired.items():
    for d in ds: E.setdefault(a, set()).add('D' + d); E.setdefault('D' + d, set()).add(a)
def links(a, b):
    seen = front = {a}; k = 0
    while b not in seen: front = {y for q in front for y in E[q]} - seen; seen = seen | front; k += 1
    return k
rows = []
for r in turn:
    cols = (X if r[0] == 'Z' else Z) + D; v = [float(q) for q in turn[r].split()]; assert len(v) == 13
    rows += [(links(r, c), t, r, c) for c, t in zip(cols, v)]
print('arXiv:2112.03708, figure 12b page 16, table II page 21')
print('links on the chip', sum(map(len, E.values())) // 2, ' pairs', len(rows))
for k in sorted({q[0] for q in rows}):
    s = sorted([q for q in rows if q[0] == k], key=lambda q: -q[1])
    print(f'{k} links away: {len(s)} pairs, middle {st.median(q[1] for q in s):.1f} degrees, {sum(q[1] >= 1 for q in s)} at 1 degree or more:',
          ', '.join(f'{r} pulsed, {c} turned {t}' for _, t, r, c in s if t >= 1) or 'none')
