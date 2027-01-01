# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys

rows = {}
for line in open(sys.argv[1]):
    if line.strip() and not line.startswith("#"):
        cells = [c.strip() for c in line.split("|")]
        rows.setdefault(cells[0], []).append(cells[1:])

print("EVERY WAIT, BY OBJECT (milliseconds; minus means the light comes first)")
seen = []
for r in rows["WAIT"]:
    if r[0] not in seen:
        seen.append(r[0])
for name in seen:
    print("\n" + name)
    for r in rows["WAIT"]:
        if r[0] == name:
            wait = "no number" if r[3] == "-" else r[3]
            if r[4] != "-":
                wait += " (%s; %s)" % (r[4], r[5])
            print("  %s, %s: %s. %s. [%s, %s]" % (r[1], r[2], wait, r[8], r[7], r[6]))

print("\n\nMAXI J1820+070, 17 APR 2018: THE WAIT BY COLOR")
for m in ("peak", "middle"):
    pts = [(float(r[1]), float(r[2]), float(r[3])) for r in rows["COLOR"] if r[0] == m]
    print("\n%s of the bump, read by eye" % m)
    for nm, wait, err in pts:
        print("  %.1f nm: %.0f, error about %.0f" % (nm, wait, err))
    spread = pts[-1][1] - pts[0][1]
    print("  bluest to reddest: %.0f later, or %.1f times one point's error" % (spread, spread / pts[0][2]))
    print("  each step redder is later:", all(b[1] > a[1] for a, b in zip(pts, pts[1:])))
    s = [r for r in rows["SLOPE"] if r[0] == m][0]
    span = (pts[-1][0] - pts[0][0]) * 10 / 1000
    mid, down, up = (float(x) * span for x in s[1:4])
    print("  the paper's own slope over the same colors: %.1f, from %.1f to %.1f (%s)" % (mid, mid - down, mid + up, s[4]))
    print("  that slope is %.1f of its own errors above zero" % (mid / down))

print("\n\nDID THE COLOR ORDER HOLD IN THE SIX RUNS?")
for r in rows["RUN"]:
    print("  run %s, %s, %s colors: %s" % tuple(r[:4]))

print("\n\nONE COLOR AGAINST ANOTHER, NO X-RAYS IN THE COMPARISON")
for r in rows["OTHER"]:
    print("  %s, %s, %s: %s (down %s, up %s). %s. [%s, %s]" % (r[0], r[1], r[2], r[3], r[4], r[5], r[8], r[6], r[7]))
