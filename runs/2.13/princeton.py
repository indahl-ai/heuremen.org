# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os, statistics
here = os.path.dirname(os.path.abspath(__file__))
path = next(p for p in (os.path.join(here, 'princeton_points' + e) for e in ('.txt', '.text')) if os.path.exists(p))
groups = {}
for line in open(path):
    if line.strip() and not line.startswith('#'):
        where, qubit, energy, timing = line.rstrip('\n').split('\t')
        groups.setdefault(where, []).append((qubit, energy, timing))
print('Princeton, arXiv:2612.10217. Share of the loss that is energy = timing lifetime over twice the energy lifetime.')
print('Our sum from their averages, made after their paper came out. Table 7 is the batch made in a worse vacuum.')
print('Read %d qubits.' % sum(map(len, groups.values())))
for where, rows in groups.items():
    print('\n' + where + '\nqubit  energy  timing  share')
    share = []
    for qubit, energy, timing in rows:
        share.append(float(timing) / (2 * float(energy)))
        print('%5s  %6s  %6s  %4.0f%%' % (qubit, energy, timing, 100 * share[-1]))
    print('middle %.0f%%, from %.0f%% to %.0f%%. Over half: %d of %d' % (100 * statistics.median(share), 100 * min(share), 100 * max(share), sum(x > 0.5 + 1e-9 for x in share), len(share)))
