# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""3.3 rerun, second check, 30 Dec 2026: Vicari's kingston pairs (Zenodo 24460300) by vicari_jazz.py as it stands; the turn in kHz, both ends of each pair, beside the author's own four values as listed in RESULT_VICARI_JAZZ_claims.md."""
import sys,os; sys.path.insert(0,os.path.expanduser('~/repo/checks/reads_claims_code')); import vicari_jazz as V
r=V.summarize(V.analyze(V.load_real())); print(__doc__)
for p in sorted({k[0] for k in r}): a,b=r[p,0]['zeta_kHz'],r[p,1]['zeta_kHz']; print(p,'kHz from each end %.3f %.3f, middle %.3f | jobs %d'%(a,b,(a+b)/2,r[p,0]['n']))
