# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
n = 0
for i, pg in enumerate(pymupdf.open(sys.argv[1])):
    t = re.sub(r'\s+', ' ', pg.get_text())
    for w in (r'The linear Spearman correlation coe.{1,3}cient is 0\.9[03]', r'Klein-Wolt et al\. \(2002\), for a total of 8 cycles', r'These four cycles are not included here', r'These four additional cycles are added in Fig\. 8', r'No correlation is either found between the amplitude of the spike.{0,60}', r'a possible correlation between the amplitude of the radio .{0,60}'):
        for m in re.finditer(w, t): n += 1; print('arXiv:0712.0456 page %d: "%s"' % (i + 1, m.group(0)))
print('quotes found', n)
