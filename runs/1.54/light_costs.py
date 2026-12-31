# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def page(f, n): return re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text()).replace('- ', '')
def say(name, n, f, pats):
    print(name + ', page %d:' % n); t = page(f, n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b, c, d = sys.argv[1:5]
say('Sydney and IBM 2026, arXiv:2607.12118', 11, a, (r'every four gate timesteps, it is returned to the computational ba ?sis and measured', r'XY4 dy ?namic decoupling \[51, 52\] is performed on the other qubits', r'the quality of mid-circuit measurements is limited'))
t = page(a, 14); t = t[:t.index('Average fidelity')]
v = {int(q): float(x) for q, x in re.findall(r'\b([1-5][2-6]) (0\.\d+)', t)}
print('   figure 6, page 14: average fidelity of all the other qubits when this one is read over and over')
for even in (True, False):
    r = {q: x for q, x in sorted(v.items()) if (sum(map(int, str(q))) % 2 == 0) == even}
    print('   digits add to an %s number, %d qubits, %.3f to %.3f:' % ('even' if even else 'odd', len(r), min(r.values()), max(r.values())), ', '.join('q%d %.3f' % k for k in r.items()))
print('   qubits in the block: %d; below 0.965: %d' % (len(v), sum(x < .965 for x in v.values())))
say('IBM 2023, arXiv:2305.10508', 3, b, (r'increasing with readout power: the anti ?-?Zeno regime', r'the decay rate decreas ?ing with increasing readout strength'))
print('   figure 2, averages of the points drawn in the file, losses a millisecond: panel d 25.6 under 0.1 photon (9 points) to 39.5 above 3 photons (6 points); panel f, qubit tuned to another pitch, 40.6 to 29.2')
say('Amazon 2026, arXiv:2603.13857', 6, c, (r'we apply a continuous-wave readout drive',))
print('   figure 3c, read by eye by two readers: at the pitch for state 1, lifetime about 21 microseconds at the weakest tone and about 12 at the strongest; at the pitch for state 0, about 20 to 22 throughout')
say('Berkeley 2021, arXiv:2003.03307', 12, d, (r'performing a Ramsey measure ?ment with neighboring qutrits in the \|1.\s?or \|2.\s?states',))
t = page(d, 5); i = t.index('Q1/Q2 Q2/Q3'); t = t[i:i + 260].replace('−', '-'); print('   table I, page 5, kHz, and degrees a microsecond (times 0.36):')
out = []
for k in ('α12', 'α21'):
    x = [int(u) for u in re.findall(r'-?\d+', t[t.index(k) + 3:])[:4]]; out += x
    print('   %s' % k, x, [round(u * .36) for u in x])
print('   smallest and largest size: %.0f and %.0f degrees a microsecond' % (min(map(abs, out)) * .36, max(map(abs, out)) * .36))
