# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
t = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in pymupdf.open(sys.argv[1])]
print('arXiv:1212.5459')
for n, p in ((1, r'Instead of the usual decaying sinusoid.{0,170}'), (2, r'best-.{1,3}t sum of two decaying sinusoids'), (2, r'The frequency di.{1,40}ranges from 0 to 1\.76 MHz'), (2, r'giving 1/Γrts = 0\.79 ms'), (1, r'The .{1,3}uctuation in the frequency di.{0,120}'), (2, r'repeating this sequence every .texp = 6 µs|allows repeat- ?ing this sequence every .{1,8}= 6 µs'), (2, r'postselects the qubit in .0.and even parity'), (3, r'initially and .{1,3}nally in .{0,200}'), (4, r'FIG\. 3\..{0,260}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
print('page 2, figure 1(a): the wait test runs to 12 microseconds; figure 1(c): repeats over 2.5 hours')
