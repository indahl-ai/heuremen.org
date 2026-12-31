# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
T = lambda f: [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in pymupdf.open(f)]
a, b = T(sys.argv[1]), T(sys.argv[2])
def say(name, t, L):
    print(name)
    for n, p in L:
        m = re.search(p, t[n - 1]); print('  page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
say('Innsbruck, calcium, arXiv:0706.3186', a, ((4, r'let the .{0,120}within a few milliseconds'), (4, r'Fig\. 3 shows the resulting parity.{0,170}'), (4, r'After a waiting time ranging from 0.1 to 200 ms'), (4, r'time constant .{0,20}ms'), (5, r'all single-ion coherences.{0,30}'),
    (6, r'Two-ion parity signal measured.{0,60}'), (6, r'Because of the randomization.{0,110}'), (6, r'half-width .{0,18}ms'), (6, r'correlated but not entangled')))
say('NIST, aluminum, arXiv:1101.3766', b, ((1, r'Correlation signals from the two atoms.{0,110}'), (1, r'atomic superposition states evolve.{0,40}'), (2, r'yields a relative coherence time.{0,22}'), (2, r'inter-ion spacing.{0,10}'), (2, r'which is uniformly randomized.{0,20}'), (2, r'\(f\) 5 s, 100 probes'), (3, r'measured coherence time of 9\.7 s')))
print('our sums: 9.7 + 6.9 = %.1f; 9.7 - 3.1 = %.1f' % (9.7 + 6.9, 9.7 - 3.1))
