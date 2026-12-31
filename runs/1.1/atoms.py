# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import math, re, sys, pymupdf
def page(f, n): return re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text()).replace('- ', '')
def say(name, n, f, pats):
    print(name + ', page %d:' % n); t = page(f, n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b, c, z = sys.argv[1:5]
say('Berkeley 2026, arXiv:2606.24869', 3, a, (r'phase shift of .{1,3}ϕ = 0\.03\(5\) rad', r'the total time the cav ?ity is filled with probe photons', r'To accentuate this effect, we operate purposely at weak shielding', r'the average phase shift on the data qubit is proportional to the total time', r'0\.020\(2\) rad/.s', r'Ramsey phase shift slope is reduced to 0\.002\(2\) rad/.s', r'increased from F = 96\(2\)% to F = 99\(2\)%'))
print('   0.020 (0.002) radians a microsecond is %.1f degrees (%.1f)' % (math.degrees(.020), math.degrees(.002)))
print('   0.002 (0.002) radians a microsecond is %.1f degrees (%.1f)' % (math.degrees(.002), math.degrees(.002)))
print('   0.03 (0.05) radians, at the strongest shield, is %.0f degrees (%.0f)' % (math.degrees(.03), math.degrees(.05)))
say('Atom Computing, arXiv:2305.19119', 4, b, (r'phase shift of .{1,3} ?=1\.59\(2\) radians in the Ramsey fringe',))
say('Atom Computing, arXiv:2305.19119', 5, b, (r'The hiding light alone contributes negligible phase shift',))
print('   1.59 (0.02) radians is %.0f degrees (%.0f)' % (math.degrees(1.59), math.degrees(.02)))
say('Berkeley 2022, arXiv:2205.14138', 4, c, (r'within about 20 .m of the cavity center', r'larger distance of roughly 35 .m from the cavity center'))
say('Zurich, arXiv:2112.03708', 15, z, (r'we sweep the amplitude of the readout pulse', r'the phase deviation to a quadratic model'))
