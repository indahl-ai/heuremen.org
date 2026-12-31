# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
c, z = [[re.sub(r'\s+', ' ', p.get_text()) for p in pymupdf.open(f)] for f in sys.argv[1:3]]
t = c[4]
def grid(tag):
    m = re.search(r'R3 ' + tag + r' ((?:[-\d.]+ ){9})', t) or re.search(tag + r' ((?:[-\d.]+ ){9})', t)
    return [None if x == '-' else float(x) for x in m.group(1).split()]
print('Chalmers, arXiv:2208.05879, figure 5: chance in 100 of a phase error in a qubit that was not the target')
one, two = grid('Single-Tone'), grid('Two-Tone'); r = []
for i in range(9):
    if one[i] is None: continue
    p, q = i // 3 + 1, i % 3 + 1
    print('pulse on %d, qubit %d: %.2f with one tone, %.2f in the two-tone run%s' % (p, q, one[i], two[i], ', no second tone on this one' if p == 1 else ''))
    if p > 1: r.append(two[i] / one[i])
print('the four with a second tone went up %s times, %.2f on average' % (', '.join('%.1f' % x for x in r), sum(r) / 4))
print('lowest and highest with one tone: %.2f and %.2f' % (min(x for x in one if x is not None), max(x for x in one if x is not None)))
print('Zurich, arXiv:1801.07904, page 6, in their words:')
for pat in (r'for exam ?ple the large.{0,40}|.{60}11%.{100}', r'Q2 is most strongly.{330}'):
    m = re.search(pat, z[5]); print('  ' + (m.group(0) if m else 'NOT FOUND'))
