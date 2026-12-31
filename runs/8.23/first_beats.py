# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os, sys
H = os.path.abspath(sys.argv[1]) + '/'; os.environ['SET'] = '_j1820'; sys.argv = ['x', 'none']
C = {'__file__': H + 'climbs.py', '__name__': 'x'}; exec(compile(open(H + 'climbs.py').read(), 'climbs.py', 'exec'), C); G = C['P']['GR']; R = []
for r in C['PK']:
    o = r['pointing']
    if o in C['META']:
        L, M = int(C['META'][o][0]), int(C['META'][o][1]); b, _ = C['beats'](G[L].bin(C['Z']['P_' + o]), M, L, 1); R.append((float(r['mjd']), 10 ** b[0], o))
print('visit day beat'); [print('%s %.2f %.4f' % (o, t, b)) for t, b, o in sorted(R)]
