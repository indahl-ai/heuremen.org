# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, math, pymupdf
d = pymupdf.open(sys.argv[1]); rows = []
for k in (26, 27):
    lab = re.findall(r'\b([AC])(\d+) (\d\.\de[-+]\d\d)\((\d\.\de[-+]\d\d)\)', re.sub(r'\s+', ' ', d[k].get_text()))
    panel = []
    for a, q, v, e in lab:
        if a == 'A': panel.append([q, {}])
        else: panel[-1][1][q] = (float(v), float(e))
    for i in range(0, len(panel), 3):
        (r, read), (_, wait) = panel[i], panel[i + 1]
        for q in read: rows.append((r, q, read[q], wait[q]))
print('arXiv:2207.04836, figures C1 and C2, pages 27 and 28: error per step for the unread qubit')
for r, q, a, b in rows:
    g = a[0] - b[0]; e = math.hypot(a[1], b[1])
    print('  Q%s read, Q%s watched: %.4f with the readout, %.4f with the wait, %s%s' % (r, q, a[0], b[0], 'worse' if g > 0 else 'better' if g < 0 else 'level', ', by more than twice the error' if g > 2 * e else ''))
n = lambda f: sum(1 for x in rows if f(x[2][0] - x[3][0]))
print('worse in %d of %d pairs, better in %d, level in %d' % (n(lambda g: g > 0), len(rows), n(lambda g: g < 0), n(lambda g: g == 0)))
print('worse by more than twice the error in %d' % sum(a[0] - b[0] > 2 * math.hypot(a[1], b[1]) for _, _, a, b in rows))
print('page 11: the follow-up on Q24 gave an added error of 0.0017 (0.0010). Their equation 2: sin(turn) = about the square root of 6 times the error')
for name, e in (('as printed', .0017), ('low end', .0007), ('high end', .0027)):
    print('  %s, error %.4f: a turn of %.1f degrees' % (name, e, math.degrees(math.asin(math.sqrt(6 * e)))))
print('about 6 degrees a readout, 3.7 to 7.3, if all of the added error is a turn')
print('also cited, for the fix in silicon: arXiv:2512.12648, pages 2 and 3')
