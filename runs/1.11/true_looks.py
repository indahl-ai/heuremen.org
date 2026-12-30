# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,re,glob,sys
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/')
def ours(chip,run):
    chip=chip if chip.startswith('ibm_') else 'ibm_'+chip
    m=json.load(open(P+f'{chip}/run{run}_meta.json')); out={}
    for x in m.get('circuits',[]):
        mm=re.match(r'^K(\d+)\|X$',x.get('key',''))
        if mm and 'n_looks' in x: out[int(mm.group(1))]=int(x['n_looks'])-1
    return out
def copies(chip,run):
    None
    o=ours(chip,run); seen={}; dup=[]
    for k in sorted(o):
        if o[k] in seen: dup.append(k)
        else: seen[o[k]]=k
    return dup
if __name__=='__main__':
    bad=[]
    for f in sorted(glob.glob(P+'*/run*_meta.json')):
        chip=f.split('/')[-2]; run=re.search(r'run(\d+)_',f).group(1)
        try: o=ours(chip,run)
        except Exception: continue
        if any(o[k]!=k for k in o):
            d=copies(chip,run); bad.append((chip,run,d))
    bad=sorted({(c,r,tuple(d)) for c,r,d in bad}); off=[b for b in bad if b[2]]
    print('runs whose labels are not look counts: %d; of them with copy arms (label repeats a look count): %d'%(len(bad),len(off)))
    for c,r,d in off: print('  %s run %s copy labels %s'%(c,r,d))
