# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); t = [re.sub(r'\s+', ' ', p.get_text()) for p in d]
print('arXiv:astro-ph/0510061, tables 1 and 4, pages 25 and 28: dip, observation, start, group, lowest beat a second')
low = {m.group(1): m.group(2, 3) for m in re.finditer(r'([αβ]-\d+) (\d) (\d\.\d) ', t[27])}
for m in re.finditer(r'([αβ]-\d+) (\d{5}-\d\d-\d\d-\d\d) (\d{4} \w{3} \d\d \d\d:\d\d:\d\d)', t[24]): print(' ', *m.groups(), *low[m.group(1)])
k = 0
for n, s in enumerate(t):
    for p in (r'Simultaneous infrared coverage is available for four out of .{0,3}ve of our Group 1 data sets', r'The events observed ranged from .{0,2}60 to 200 mJy', r'curve which reached an amplitude of .{0,2}30 mJy', r'In all three α-class.{0,120}', r'all these hard dips are followed by an infrared .{0,3}are', r'In Mirabel et al. \(1998\), an α-class event is observed to be followed by a .{0,3}are that peaked at .{0,2}10 mJy', r'can be explained as a summation of Class C sub-.{0,3}ares', r'peak frequency at 4-second resolution'):
        m = re.search(p, s)
        if m: k += 1; print('page %d: "%s"' % (n + 1, m.group(0)))
print('quotes found', k)
