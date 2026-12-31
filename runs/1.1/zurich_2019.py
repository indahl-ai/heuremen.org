# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
T = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '').replace('\ufb00', 'ff').replace('\ufb01', 'fi') for p in pymupdf.open(sys.argv[1])]
print('arXiv:1902.06946')
for page, words in ((8, 'The readout pulses are 200 ns long square pulses'),
                    (8, 'the readout of qubit A induces a deterministic phase shift on qubits D1 and D2 of 33.4'),
                    (8, 'and 33.2'), (8, 'readout pulse is below 0.3%'),
                    (8, 'shifts from off-resonantly driving the coupling resonators'),
                    (8, 'we compensate for these phase shifts using virtual Z gates'),
                    (4, 'However, we possibly over-correct this source of error')):
    print(f'page {page}:', words if words in T[page - 1] else 'NOT FOUND: ' + words)
print('200 ns is', 200 / 1000, 'microseconds')
print('not printed in the paper: an error on either turn, its direction, or how much was left after turning back')
