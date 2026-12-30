# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np

READ = .2

def beside(values, contrast, name, ref=None, power=4, say=True, ids=None):
    None
    v = np.asarray(values, float).ravel(); c = np.ones(v.shape) if contrast is None else np.abs(np.asarray(contrast, float).ravel())
    d = v - (0 if ref is None else np.asarray(ref, float).ravel()); ok = np.isfinite(v); w = np.where(ok, np.nan_to_num(c) ** power, 0.0)
    seen = np.isfinite(d)
    r = dict(name=name, n=v.size, mean=float(v[ok].mean()) if ok.any() else np.nan, middle=float(np.median(v[ok])) if ok.any() else np.nan,
             weighted=float((w[ok] * v[ok]).sum() / w[ok].sum()) if w.sum() > 0 else np.nan, up=int((d[seen] > 0).sum()), down=int((d[seen] < 0).sum()), flat=int((d[seen] == 0).sum()),
             unread=int((~seen).sum()), from_ref=ref is not None)
    good = seen & (c >= READ); r.update(up_read=int((d[good] > 0).sum()), down_read=int((d[good] < 0).sum()), top=[], top_share=np.nan)
    if ids is not None:
        add = {}
        for n, x, k in zip(ids, v, ok):
            if k: add[n] = add.get(n, 0.0) + x
        r['top'] = sorted(add.items(), key=lambda p: -abs(p[1]))[:4]; total = sum(add.values()); r['top_share'] = sum(x for _, x in r['top']) / total if total else np.nan
    if say: print(line(r))
    return r

def line(r):
    more = ' | contrast %s or more: up %d, down %d' % (str(READ).lstrip('0'), r['up_read'], r['down_read'])
    if r['top']: more += ' | most of the mean: %s (signed share %.0f%%; can pass 100 or turn negative when large ones cancel)' % (', '.join(str(n) for n, _ in r['top']), 100 * r['top_share'])
    return '%s: mean %+.4f | middle qubit %+.4f | read-weighted %+.4f | up %d, down %d, flat %d, no figure %d, of %d qubits (from %s)' % (
        r['name'], r['mean'], r['middle'], r['weighted'], r['up'], r['down'], r['flat'], r['unread'], r['n'], 'the reference' if r['from_ref'] else 'zero') + more
