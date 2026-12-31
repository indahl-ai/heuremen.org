# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def show(name, f, n, pats):
    t = re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('- ', '')): t = t.replace(a, b)
    print('%s, page %d:' % (name, n))
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b, c = sys.argv[1:4]
show('8.6, arXiv:1812.09907', a, 3, (r'The 90% upper limit on the marginalized PF is 8\.6%',))
show('15, arXiv:2306.04057', b, 4, (r'< ?15', r'The upper limits are computed at 99 % level'))
show('19, arXiv:2407.05871, where 1% left over means 99% sure', c, 6, (r'We used p = 1% to match our detection criteria',))
show('19, the same paper', c, 7, (r'63.7 .{0,6}< ?19',))
