# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys, statistics
rows = [[c.strip() for c in l.split("|")] for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
runs = {}
for r in rows:
    runs.setdefault((r[0], r[1], r[2]), []).append(100 * (float(r[5]) / float(r[4]) - 1))
print("arXiv:2207.06838, page 18: the team's mean against IBM's stated number, in percent, qubits 0 to 4")
for (name, day, hours), d in runs.items():
    print("  %-12s %-9s %2s hours: %s   middle %+.0f" % (name, day, hours, "  ".join("%+.0f" % x for x in d), statistics.median(d)))
gaps = [x for d in runs.values() for x in d]
print("rows:", len(gaps), " lower than IBM's:", sum(x < 0 for x in gaps), " higher:", sum(x > 0 for x in gaps))
print("middle of all rows: %.1f percent" % statistics.median(gaps))
qubits = {}
for r in rows:
    qubits.setdefault((r[0].split()[0], r[3]), []).append(100 * (float(r[5]) / float(r[4]) - 1))
one = [statistics.mean(v) for v in qubits.values()]
print("qubits:", len(one), " lower on average:", sum(x < 0 for x in one), " middle: %.1f percent" % statistics.median(one))
