# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
r = lambda f, n: re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text())
print('arXiv:astro-ph/0405398, table 2, page 5: day, sharp beat a second')
for m in re.finditer(r'(516[45]\d\.\d) (\d\.\d+) ± ', r(sys.argv[1], 5)): print(' ', m.group(1), m.group(2))
t = r(sys.argv[2], 7); a, b = t[t.index('TABLE 1'):t.index('TABLE 2')], t[t.index('TABLE 2'):]
day = {m.group(2): m.group(1) for m in re.finditer(r'(516[89]\d\.\d) (\d+)[ef]? \d\.\d\d ', a)}
print('arXiv:astro-ph/0105395, tables 1 and 2, page 7: day, sharp beat a second')
for m in re.finditer(r'(?<![\d.])([1-7]) (\d\.\d{3}) ± ', b): print(' ', day.get(m.group(1)), m.group(2))
t = r(sys.argv[3], 8); m = re.search(r'H 623\.7.*?16\.7', t)
print('arXiv:astro-ph/0105115, table 1, page 8, the infrared (H) row, days after 51000: "%s"' % m.group(0))
print('the infrared starts down on day 51654.2 and starts up again on day 51688')
