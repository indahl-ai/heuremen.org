# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json, glob, statistics as st
B='~/repo/darkwave_daily'
WATCH={'ibm_kingston':[147,87,13,34,45,96,113],'ibm_marrakesh':[45,13,34,96,113,136,121,88,5,131]}
for chip,qs in WATCH.items():
    rows=[]
    for f in sorted(glob.glob(f'{B}/day_*_{chip}/kick_table_*.json')):
        t=json.load(open(f)); k=t['kicks']; day=f.split('/day_')[1][:8]
        kept=[v['coherence_kept'] for v in k.values() if v.get('coherence_kept') is not None]
        rows.append((day, st.median(kept), {q:(k.get(str(q),{}).get('coherence_kept'), k.get(str(q),{}).get('deg_per_readout')) for q in qs}))
    print(f'== {chip}: {len(rows)} fires, {rows[0][0]} to {rows[-1][0]}')
    for q in qs:
        ks=[r[2][q][0] for r in rows if r[2][q][0] is not None]; ds=[r[2][q][1] for r in rows if r[2][q][1] is not None]
        if not ks: print(f'  q{q}: not a target'); continue
        above=sum(1 for r in rows if r[2][q][0] is not None and r[2][q][0]>1.05); below=sum(1 for r in rows if r[2][q][0] is not None and r[2][q][0]<0.7)
        print(f'  q{q}: kept median {st.median(ks):.3f} (min {min(ks):.3f}, max {max(ks):.3f}); fires kept>1.05: {above}, kept<0.70: {below}; turn median {st.median(ds):+.1f} deg/readout (range {min(ds):+.1f} to {max(ds):+.1f})')
    print('  chip median kept per fire: '+' '.join(f'{r[1]:.3f}' for r in rows[:12])+' ...')
