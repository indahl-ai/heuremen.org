# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def say(name, n, f, pats):
    t = re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text()).replace('- ', '').replace('ﬀ', 'ff').replace('ﬁ', 'fi').replace('ﬂ', 'fl').replace('ﬃ', 'ffi')
    print(name + ', page %d:' % n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b, c = sys.argv[1:4]
say('Karlsruhe, arXiv:1901.05352', 1, a, (r'continuous measurement over 19 hours', r'The qubit transition frequency displays telegraphic noise with multiple stationary points'))
say('Karlsruhe, arXiv:1901.05352', 2, a, (r'than the observed 5-?140 kHz',))
say('Chalmers, arXiv:1901.04417', 3, b, (r'exhibits switching between two different transition frequencies',))
say('MIT, arXiv:1508.06299', 6, c, (r'with set 2 being taken approximately ~?17 h after set 1', r'The average of all traces from set 1 exhibits a purely exponential decay', r'set 2 exhibits a faster shorttime decay and clear non-?exponential behavior'))
say('MIT, arXiv:1508.06299', 7, c, (r'course of several weeks, we observed transitions between these two characteristic modes of behavior every few days',))
