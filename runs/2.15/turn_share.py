# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys
print('arXiv:2610.23840, figure 18, page 19: our measurement of the drawn points; readouts of 1.94 and 1.14 microseconds')
sh = []
for a, t, w, p in re.findall(r'(\w+) readout, [\d.]+ microseconds, at ([\d.]+): wait -([\d.]+), pulse -([\d.]+)', open(sys.argv[1]).read()):
    w, p = float(w), float(p); sh.append(100 * w / p)
    print('%s readout at %s: light off %.1f degrees, light on %.1f, extra %.1f, share there without light %.0f%%' % (a, t, w, p, p - w, 100 * w / p))
print('light on turned further at %d points; share there without light %.0f to %.0f%%' % (len(sh), min(sh), max(sh)))
