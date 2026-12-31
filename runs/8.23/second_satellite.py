# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
t = re.sub(r'\s+', ' ', pymupdf.open(sys.argv[1])[2].get_text())
print('arXiv:2303.00481, table 1, page 3, beats a second')
s = t[t.index('Date Telescope'):t.index('was de')]
for m in re.finditer(r'(2018-\d\d-\d\d )?(NICER|HXMT) (\d{5}\.\d+) (\S+) (\d\.\d+)±(\d\.\d+)', s): print(' ', (m.group(1) or 'same day   ').strip(), m.group(2), 'day', m.group(3), 'beat', m.group(5), 'error', m.group(6))
