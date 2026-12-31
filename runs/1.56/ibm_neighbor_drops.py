# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1])
def show(n, pats):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('IBM, arXiv:2204.03104, page %d:' % n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
show(1, (r'We attribute this increased dephasing to random in time Z-?phase kicks on the control qubit due to the interplay between spectator relaxation and the control-spectator ZZ-?interaction',))
show(2, (r'on qubits from an IBM Quantum Falcon R5 device', r'with every additional spectator qubit being prepared in the \|1⟩-?state, starting from spectator Q1, the dephasing rate of the control qubit increases', r'In the ensemble average of many such shots, this shot-by-shot random phase accumulation manifests as an effective dephasing'))
show(4, (r'can be intuitively understood as a single phase-kick due to the ZZ-coupling when an excited spectator qubit relaxes', r'Without any CPMG pulses the control .{0,20}280 µs drops to .{0,20}30 µs when all three spectators are in state \|1⟩', r'with a full revival at n ≈ ?160'))
