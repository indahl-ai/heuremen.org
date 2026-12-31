# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
t = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2001.00713')
for n, p in ((5, r'equivalent width \(EW\) of .{1,3}100 eV'), (6, r'upper limit for the EW of the iron K.{0,30}6\.13 eV'), (4, r'upper limit of 2\.68 eV'), (10, r'limit of 6\.13 eV and 2\.86 eV'), (6, r'EW of .{1,3}61 eV'), (6, r'Table 1\. List.{0,260}'), (2, r'.{260}tentatively claimed in the XMM-Newton.{0,120}'), (7, r'EW.{0,200}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
for n, p in ((8, r'EW \(eV\).{0,60}'), (9, r'upper limit of 7\.36 eV'), (6, r'Swift J1756\.9.2508 RXTE.{0,130}'), (10, r'varied moderately by a factor of up to 25%'), (11, r'.{200}oxygen.{0,200}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
print('table 2, page 7, brightness 6.65, 6.14, 5.14, 6.00: lowest is %.0f%% under the highest' % (100 * (1 - 5.14 / 6.65)))
