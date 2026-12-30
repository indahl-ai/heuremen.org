# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import glob, json, os, numpy as np
H = os.path.expanduser('~/repo/darkwave_daily')
def coherence(z, key_n, arm, m):
    v = []
    for b in 'XY':
        bits = np.unpackbits(z[f'{key_n}|{arm}|{b}'], axis=1)[:, ::-1][:, :m]
        v.append(1 - 2 * bits.mean(0))
    return np.hypot(*v)
for chip in ('ibm_kingston', 'ibm_marrakesh'):
    fires = []
    for d in sorted(glob.glob(f'{H}/day_2026*_{chip}')):
        day = os.path.basename(d).split('_')[1]
        if not ('20261102' <= day <= '20261202') or not os.path.exists(f'{d}/raw.npz'): continue
        m = len(json.load(open(f'{d}/job_daily_table.json'))['S']); z = np.load(f'{d}/raw.npz')
        with np.errstate(divide='ignore', invalid='ignore'): r = coherence(z, 4, 'M', m) / coherence(z, 4, 'D', m)
        fires.append((day, float(np.median(r[np.isfinite(r)])), m))
    v = np.array([f[1] for f in fires]); g = np.random.default_rng(20261220)
    lo, hi = np.percentile([np.median(g.choice(v, len(v))) for _ in range(5000)], [2.5, 97.5])
    print(f"{chip} fires {len(v)} ({fires[0][0]} to {fires[-1][0]}), targets/fire {sorted({f[2] for f in fires})} | median coherence kept {np.median(v):.4f} "
          f"[{lo:.4f}, {hi:.4f}] | fires range {v.min():.4f}-{v.max():.4f}")
