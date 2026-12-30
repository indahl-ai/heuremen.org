# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import glob, gzip, os, re, sys, types
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); KIND = dict(L='S1', X='u1', B='u1', I='>i2', J='>i4', K='>i8', E='>f4', D='>f8', A='S')
def value(v):
    v = v.strip()
    if v.startswith("'"): return re.match(r"'((?:[^']|'')*)'", v)[1].replace("''", "'").rstrip()
    v = v.split('/')[0].strip()
    if v in ('T', 'F'): return v == 'T'
    try: return int(v)
    except ValueError:
        try: return float(v.replace('D', 'E'))
        except ValueError: return v
def header(b, at):
    None
    h = {}; last = None
    while True:
        c = b[at:at + 80].decode('latin-1'); at += 80; k = c[:8].rstrip()
        if k == 'END': break
        if len(c) < 80: raise ValueError('header runs off the file')
        if k == 'CONTINUE' and last and isinstance(h[last], str) and h[last].endswith('&'): h[last] = h[last][:-1] + value(c[8:])
        elif c[8:10] == '= ' and k not in h: h[k] = value(c[10:]); last = k
        elif c[8:10] != '= ': last = None
    return h, at + (-at) % 2880
class Table:
    def __init__(t, raw, h):
        t.n, t.cols, off = h['NAXIS2'], {}, 0
        for i in range(1, h['TFIELDS'] + 1):
            m = re.match(r'(\d*)([LXBIJKEDA])', h['TFORM%d' % i])
            if not m or re.match(r'\d*[PQ]', h['TFORM%d' % i]): raise ValueError('column form ' + h['TFORM%d' % i])
            r = int(m[1] or 1); k = m[2]; w = (r + 7) // 8 if k == 'X' else r if k in 'AL' else r * np.dtype(KIND[k]).itemsize; t.cols[h['TTYPE%d' % i].upper()] = (off, w, r, k, h.get('TZERO%d' % i, 0), h.get('TSCAL%d' % i, 1), h['TTYPE%d' % i], tuple(int(x) for x in re.findall(r'\d+', h.get('TDIM%d' % i, '')))[::-1]); off += w
        assert off == h['NAXIS1'], (off, h['NAXIS1']); t.raw = np.frombuffer(raw, np.uint8, t.n * h['NAXIS1']).reshape(t.n, -1); t.names = [c[6] for c in t.cols.values()]; t.done = {}
    def __len__(t): return t.n
    def __getitem__(t, name):
        name = name.upper()
        if name not in t.done:
            off, w, r, k, z, s, _, dim = t.cols[name]; b = np.ascontiguousarray(t.raw[:, off:off + w])
            if k == 'X': v = np.unpackbits(b, axis=1)[:, :r].astype(bool)
            elif k == 'A': v = np.char.rstrip(np.frombuffer(b.tobytes(), 'S%d' % max(w, 1)).astype('U'))
            elif k == 'L': v = b == ord('T'); v = v[:, 0] if r == 1 else v
            else:
                v = np.frombuffer(b.tobytes(), KIND[k]).reshape(t.n, r); v = v.astype(v.dtype.newbyteorder('=')); v = v.astype(np.int64) + int(z) if k in 'BIJK' and s == 1 and z else v * s + z if s != 1 or z else v; v = v[:, 0] if r == 1 else v
            t.done[name] = v.reshape(t.n, *dim) if len(dim) > 1 and int(np.prod(dim)) == r else v
        return t.done[name]
    def __iter__(t): return (Row(t, i) for i in range(t.n))
class Row:
    def __init__(r, t, i): r.t, r.i = t, i
    def __getitem__(r, name): return r.t[name][r.i]
class Part:
    def __init__(p, h, raw): p.header, p.raw, p.name = h, raw, h.get('EXTNAME', 'PRIMARY'); p.kept = None
    @property
    def data(p):
        if p.kept is None and p.raw is not None: p.kept = Table(p.raw, p.header)
        return p.kept
def open(path):
    f = gzip.open(path, 'rb') if __builtins__open(path, 'rb').read(2) == b'\x1f\x8b' else __builtins__open(path, 'rb'); b = f.read(); f.close(); out = []; at = 0
    while at < len(b) - 79 and b[at:at + 80].strip(b'\0 '):
        h, at = header(b, at); n = [h['NAXIS%d' % (i + 1)] for i in range(h.get('NAXIS', 0))]; size = abs(h.get('BITPIX', 8)) // 8 * int(np.prod(n)) + h.get('PCOUNT', 0) if n else 0
        if size and h.get('XTENSION', '') != 'BINTABLE': raise ValueError('not a table: ' + str(h.get('XTENSION')))
        out.append(Part(h, b[at:at + size] if h.get('XTENSION') == 'BINTABLE' else None)); at += size + (-size) % 2880
    return out
import builtins; __builtins__open = builtins.open
def getheader(path, i=0): return open(path)[i].header
def stand_in():
    try: import astropy.io.fits; return False
    except ImportError: a, b, c = types.ModuleType('astropy'), types.ModuleType('astropy.io'), types.ModuleType('astropy.io.fits'); c.open, c.getheader = open, getheader; a.io, b.fits = b, c; sys.modules.update({'astropy': a, 'astropy.io': b, 'astropy.io.fits': c}); return True
def one(f):
    from astropy.io import fits
    a, b = fits.open(f), open(f); bad = []; n = 0
    if len(a) != len(b): return f, 0, ['%d parts, %d' % (len(a), len(b))]
    for p, q in zip(a[1:], b[1:]):
        for k in p.header:
            if k and k not in ('COMMENT', 'HISTORY', 'CONTINUE') and p.header[k] != q.header.get(k) and not (p.header[k] == '' and not q.header.get(k)): bad.append('%s %s' % (p.name, k))
        for c in p.columns.names:
            n += 1
            try: same = np.array_equal(np.asarray(p.data[c]), np.asarray(q.data[c]), equal_nan=np.asarray(p.data[c]).dtype.kind == 'f')
            except Exception as e: same = False; bad.append(str(e)[:60])
            if not same: bad.append('%s column %s' % (p.name, c))
    return f, n, bad
if __name__ == '__main__' and sys.argv[1] == 'plant':
    from concurrent.futures import ProcessPoolExecutor
    F = sorted(sum((glob.glob(H + '/raw/' + d + '/obs/*/FS*') for d in ('grs1915/xte', 'grs1915/xte/more', 'grs1915/xte/unseen')), [])) + sorted(glob.glob(H + '/raw/j17091/xte/obs/*/FS*'))[::12]
    with ProcessPoolExecutor(4) as p: R = list(p.map(one, F, chunksize=8))
    w = [r for r in R if r[2]]; print('%d RXTE files, %d columns: every header word and every value the same as astropy reads in %d files, not in %d' % (len(R), sum(r[1] for r in R), len(R) - len(w), len(w)))
    for r in w[:12]: print('  ', r[0].split('/obs/')[1], r[2][:6])
