# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os, random, statistics
here = os.path.dirname(os.path.abspath(__file__))
path = next(p for p in (os.path.join(here, 'other_labs_points' + e) for e in ('.txt', '.text')) if os.path.exists(p))
groups = {}
for line in open(path):
    if line.strip() and not line.startswith('#'):
        where, qubit, energy, timing = line.rstrip('\n').split('\t')
        groups.setdefault(where, []).append((qubit, energy, timing))
print('Share of the loss that is energy = timing lifetime over twice the energy lifetime. Our sum, made after their papers came out.')
print('The range redraws the qubits 10,000 times and keeps the middle 95%. A share over 100% means the two lifetimes moved between readings.')
print('Read %d qubits.' % sum(map(len, groups.values())))
for where, rows in groups.items():
    print('\n' + where + '\nqubit  energy  timing  share')
    share = []
    for qubit, energy, timing in rows:
        share.append(float(timing) / (2 * float(energy)))
        print('%5s  %6s  %6s  %4.0f%%' % (qubit, energy, timing, 100 * share[-1]))
    for seed in (1, 2):
        draw = random.Random(seed)
        mid = sorted(statistics.median(draw.choices(share, k=len(share))) for _ in range(10000))
        print('middle %.0f%% (%.0f to %.0f, seed %d)' % (100 * statistics.median(share), 100 * mid[250], 100 * mid[9749], seed))
    print('from %.0f%% to %.0f%%. Over half: %d of %d' % (100 * min(share), 100 * max(share), sum(x > 0.5 + 1e-9 for x in share), len(share)))
