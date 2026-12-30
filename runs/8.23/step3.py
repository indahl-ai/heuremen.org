# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Step 3's table: every visit's seconds, storm seconds, 12-15 keV rate, 4-9 keV light, background's share, color, whole 256-second pieces. No beat is read."""
import re,os,csv
R=os.path.expanduser('~/work/second check/j1820_2019/run/'); BG=.0104; print(__doc__); n={}
SZ={r['visit']:float(r['clean_event_bytes'])/float(r['filter_rows']) for r in csv.DictReader(open(os.path.expanduser('~/work/second check/j1820_visits.tsv')),delimiter='\t')}
for l in open(R+'make_out.txt'):
    m=re.match(r'  (\d{10}) ([\d.]+) \|\s*(\d+) s,\s*(\d+) quiet, in\s+(\d+) stretches, awake (\S+), detectors\s+(\d+) \|\s*(\d+) pieces.*?storm\': (\d+)\} \| light 4-9 keV (\S+), 1.2-10 keV (\S+) a detector \| color (\S+) \| 12-15 keV (\S+) a second',l)
    if not m:
        if re.match(r'  \d{10}',l): print(l.rstrip())
        continue
    o,mjd,s,q,st,aw,det,p,sp,l49,tot,col,hi=m.groups(); a=float(l49)+BG; tag=[]
    if float(l49)<=0: tag.append('AT OR UNDER BACKGROUND')
    elif a<2*BG: tag.append('BACKGROUND HEAVY')
    if int(p)==0: tag.append('NO WHOLE PIECE')
    print(f'{o[-3:]} {mjd} | {s:>5} s, storm {int(s)-int(q):>4} s, pieces {p:>2} (lost to storm {sp}) | 12-15 keV {hi:>5} | light less background {float(l49):8.4f}, background {100*BG/a:3.0f}% | color {col} | {SZ[o]:7.0f} bytes a s | {" ".join(tag)}'); [n.__setitem__(t,n.get(t,[])+[o[-3:]]) for t in tag]
print(n)
