# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import glob, math, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(os.path.join(H, '..', '..'))
IDX = glob.glob(os.path.join(R, '*_science_depot', 'FINDINGS_INDEX.md'))[0]
LEN = os.path.join(R, 'arxiv_one_readout')
bad = []; seen = set()

E = {}; cur = None
for line in open(IDX, encoding='utf-8'):
    m = re.match(r'^F(\d+[a-z]?)\. ', line)
    if m: cur = m.group(1)
    if cur: E.setdefault(cur, []).append(line)
FIRST = {k: v[0] for k, v in E.items()}; E = {k: ' '.join(''.join(v).split()) for k, v in E.items()}
WORD = (r'\b(clock|clocks|microseconds?|us|µs|lifetime|T1|T2|elapsed|waits?|waiting|delay|lag|duration|hours?|sidereal|period|cycles?|decays?|e-fold|'
        r'half-life|half-lives|tau|time|times|pace|faster|slower|later|length|age|stale|rhythm|cadence|drift|drifts|fade|fades|flicker)\b')

MAP = [l.rstrip('\n').split('\t') for l in open(H + '/TIME_LEDGER_MAP.tsv') if l.strip() and not l.startswith('#')]
placed = {}
for r in MAP:
    if len(r) != 8: bad.append('map row %s has %d fields' % (r[0], len(r)))
    for f in r[4].split(): placed.setdefault(f, []).append(r[0])
hits = [k for k in E if re.search(WORD, FIRST[k], re.I)]; made = int(re.search(r'# made against (\d+) entries', open(H + '/TIME_LEDGER_MAP.tsv').read()).group(1))
last = max(int(re.match(r'\d+', k).group()) for k in E)
twice = [k for k, v in placed.items() if len(v) > 1]; ghost = [k for k in placed if k not in E]
new = [k for k in hits if k not in placed]
print('1. index: %d entries, highest F%d; %d carry a time word in the first line; %d placed by hand' % (len(E), last, len(hits), len(placed)))
print('   placed twice: %s | placed but not in the index: %s | time-worded and not placed: %s' % (twice or 'none', ghost or 'none', ' '.join('F' + k for k in new) or 'none'))
if twice or ghost: bad.append('placement')
if new: print('   (not placed = filed after the map was made against %d entries, or reworded since; place them by hand)' % made)

def text(src):
    if re.fullmatch(r'\d+[a-z]?', src): return E.get(src)
    p = os.path.join(H, src); return ' '.join(open(p, encoding='utf-8').read().split()) if os.path.exists(p) else None
Q = {
 '351': ['0.01/week'], '415': ['7 of 8 chips', 'IBM may recalibrate when T1 reads high'], '91': ['1.4911', '1.5114', '1.4518'], '91a': ['-0.744', '-1.463', '-1.612'],
 '423': ['17/17 jobs', '0.945-1.024', '0.944-1.020', '7 of 11 jobs'], '285': ['0.785 / 0.801', '0.822 / 0.818', '27 looks'], '412': ['0.22 counted in looks', '0.26 in microseconds', '0.96-1.02 on all 7 chips'],
 '512': ['143', '1,710'], '408': ['24.6', '24.9'], '410': ['OPPOSITE SIGNS', '+0.33 to +0.55, 4/4', "can't clear 0.30"], '416': ['same sign'],
 '330': ['0.81 [0.69, 0.92] fez', '0.67 [0.53, 0.81] aachen', '0.75 [0.64, 0.85] pittsburgh', '0.81, 0.74, 0.63'], '431': ['+23 pp at 20 us', '+1.7 at 250'],
 '506': ['0.346 [0.227, 0.441]', 'only 5 days'], '454': ['-1.77 [-3.19, -0.95]', '-0.18 [-0.74, +0.58]'], '487': ['-0.86 [-1.63, -0.68]', '-1.46 [-2.30, -0.82]', 'garbles the lit readout'],
 '428': ['1.46, 1.28', '1.58, 1.90', '0.92, 0.55'], '478': ['+0.009', '+0.002', '+0.013', '+0.006'], '448': ['0.146 / 0.071 at 128', '32 PULSES'],
 '474': ['0.0243', '0.0179', '0.0364', '0.0138', '0.0169', '0.0191', '0.0196'], '27': ['62', '85%'], '490': ['0.382', '0.274'], '26': ['1.5 to 1.7', '1.3 to 1.4'],
 '494': ['0.71', '0.65', '0.48', '128'], '488': ['-0.09 [-0.19, +0.07]'], '471': ['10 HITS, 0 MISSES, 3 NOT READABLE', '4-14 pairs'], '484': ['26.7'], '248': ['2.35', '2.18'],
 '375': ['3.23', '8.27'], '247': ['+33.9', '+28.1', '+23.9'], '265': ['0.48', '0.91', '1.68', '0.50', '1.00', '2.00'], '514': ['42.08'], '451': ['0.06-0.13'],
 '457': ['18 [15.5, 28]', '132 ns'], '356': ['-51.5'], '520': ['Hanford 0.66', 'Livingston 1.06', 'factor of 2'], '517': ['+6.4 d [+3.2, +11.2]', '"+1.0 d"', '+0.1'], '510': ['370', '18 print a time'],
 '427': ['+9.51 s [+5.54, +13.48]'], '421': ['55 long-ladder runs'], '407': ['3 us gap vs back-to-back', 'NOT_ON_DISK'], '89': ['measure 2.18 us vs measure_2 1.38 us'], '447': ['EVENLY'], '519': ['0.118', '0.10', '9 neither'], '503': ['0.15'],

 '315': ['6.3-9.3%', '27.9-28.9%', '0.40 [0.24, 0.75], 0.39 [0.18, 0.67], 0.27 [0.20, 0.82]', 'CANNOT_TELL'], '373': ['2.07 [1.49, 2.66]', '1.18 [0.995, 1.40]', 'Plants pass on fez, fail on aachen'],
 '391': ['negative on 7 of 7 chips'], '482': ['0.992, 0.989, 0.950, 0.977, 0.970, 0.929', 'NOT DECIDED (known-good failed)'], '483': ['25 of 25 readable runs', 'NOT DECIDED'],
 '486': ['below 1 in 24 of 24', '3 of 3 runs'], '461': ['12 of 12 jobs'], '397': ['200-760 mrad', '48, 61, 153, 21, 102', "q102 +683"], '364': ['CANNOT_TELL in all 15 readings', '+0.014', '+0.085', '+0.040'],
 '319': ['0.69, 1.16, 1.84 deg'], '327': ['9 of 17'], '358': ['1.20 [1.05, 1.64], 1.04, 1.06', 'printed without an outcome'], '193': ['kingston gate failed'], '504': ['73-102 of 117 kept'],
 '473': ['1.23 [0.82, 1.94]', '4.07 [3.96, 4.18]', '45/10 = 3.3', 'pooled verdict reads STOPS'], '342': ['-0.07 [-0.09, -0.05]'], '344': ['one qubit, not the chip'], '365': ['30 us peak and 150 us revival', 'not recomputed'],
 '345': ['22 of 22 rounds', '6 of 6 blocks negative'], '411': ['8 of 13 series'], '409': ['gate FAILED for every effect', 'before 2003', 'before 1972'], '341': ['still unread'], '343': ['part P'],
 'RESULT_AH30.md': ['0.0% to 0.7% of random pairings', '[-2.1, -0.8] / [-2.0, -0.8]', '-0.75', '-1.21', '67', 'GW240621 sits above the center at all three', 'shuffle 50%'],
 'h2/ah30_select_out.txt': ['truth slope -1.0, own spread 0.10, amplitude ~ pitch^-0 | pass share 0.36, fit median 7.4, fade median 8.9 ms | slope read: median -0.47'],
 'RESULT_SKY.md': ['0.34', '0.32'], 'RESULT_XRAY.md': ['is the gap BETWEEN kinds of peak. It is not to be used as a ruler'], 'h2/ah30_det_out.txt': ['0.29', '1.03'],
 'h2/xray_bykind_out.txt': ['H 1743-322 n 17 | slope +1.98 [+1.39, +2.67]', 'XTE J1550-564 n 23 | slope +1.55 [+0.92, +2.54]', 'slope -0.91', 'slope -0.67', 'slope -1.05'],
 'h2/ruler_xray_held_out.txt': ['same seconds (b=0) 1.377 ; same cycles (b=1) 0.247'], 'h2/RESULT_AH22_MERGER.md': ['every best fit sits at an edge of the search grid', 'would be a new, post-hoc rule'],
 'RESULT_XPHASE.md': ['25 NOTHING_RETURNED', '16 mergers read fall below the heard line'], 'h2/xphase_read_out.txt': ['GW231206_233901', 'moved +0.75 ms FLIP DT OUTSIDE'],
 'RESULT_CALLS5.md': ['100-200 L CANNOT_TELL'], 'SGRA_THIRD_SEAT_RESULT.md': ['1.50', '4.62'], 'TWO_RINGS_RESULT.md': ['11 [5, 27]', '137 [70, 222]', '143'], 'ECHO_RESULT.md': ['0.67 [0.54, 0.81]'], 'TWO_FLICKERS_CALENDAR.md': ['2.8'],
 'GRS1915_DIPS_RESULT.md': ['rank -0.60 over 14 days, 1 in 40', 'beats +0.08, seconds +0.25', 'Seconds vary by x2.05, beats by x1.91', 'varies by only x1.10'], 'second check.md': ['+0.10 +- 0.39', '+0.04 +- 0.35', 'so 53 separate jobs on six chips'],
}
n = 0
for src, needles in Q.items():
    t = text(src)
    if t is None: bad.append('no such source: ' + src); print('   MISSING SOURCE', src); continue
    for q in needles:
        n += 1; seen.update(re.findall(r'\d[\d,]*\.?\d*', q))
        if q not in t: bad.append('%s: %s' % (src, q)); print('   NOT FOUND in %s: %s' % (('F' + src) if src[0].isdigit() else src, q))
print('2. quotes: %d checked in %d sources, %d not found' % (n, len(Q), sum(1 for b in bad if ': ' in b)))

def show(tag, *v):
    s = ' '.join('%+.2f' % x if isinstance(x, float) else str(x) for x in v); seen.update(re.findall(r'\d+\.\d+', s)); print('   ' + tag + ': ' + s)
ln = math.log
loss = lambda ratio, tick: 1 - ln(ratio) / ln(tick)
print('3. stretch (1 = keeps its own count, 0 = keeps our seconds)')
RUNS = [('fez', 'length_run/results_fez.text'), ('fez, second run', 'length_repeat/r2/fez/results_fez_r2.text'), ('kingston', 'length_run/results_kingston.text'),
        ('kingston, repeat', 'length_repeat/results_kingston_repeat.text'), ('kingston, third run', 'length_repeat/r2/kingston/results_kingston_r2.text'), ('marrakesh', 'length_run/results_marrakesh.text')]
cells = []; calls = []
for name, p in RUNS:
    t = open(os.path.join(LEN, p)).read(); a, b = map(float, re.search(r'L1 ([\d.]+) us\s+L2 ([\d.]+) us', t).groups()); tick = b / a
    D = {(int(N), L): float(x) for N, L, x in re.findall(r'R4 measured qubit, P\(1\) idle minus readout, N=(\d+) (L[12]): \+([\d.]+)', t)}
    c = [loss(D[N, 'L2'] / D[N, 'L1'], tick) for N in (4, 8)]; cells += c; show("lit qubit's extra loss, %s, tick %.3f, 4 and 8 pulses" % (name, tick), *c)
    for N, k, lo, hi, call in re.findall(r'R2 ratio k\(L2\)/k\(L1\) N=(\d+): ([\d.]+) \[([\d.]+), ([\d.]+)\].*-> (.*)', t):
        v = [loss(float(x), tick) for x in (k, lo, hi)]; calls.append((name, N, v, call)); show("neighbors' turn, %s, %s pulses" % (name, N), v[0], '[', v[1], v[2], ']', call)
s = sorted(cells); show("lit qubit's extra loss, all %d cells: least, middle, most" % len(s), s[0], (s[len(s) // 2 - 1] + s[len(s) // 2]) / 2, s[-1]); print('   nearer our seconds than the count: %d of %d' % (sum(x < .5 for x in s), len(s)))
K = [v for nme, N, v, c in calls if nme.startswith('kingston')]; print("   kingston's turn: %d of %d brackets hold 1, %d leave out 0" % (sum(v[1] <= 1 <= v[2] for v in K), len(K), sum(v[1] > 0 for v in K)))
for chip, r, tick in (('fez', (.81, .69, .92), .81), ('aachen', (.67, .53, .81), .74), ('pittsburgh', (.75, .64, .85), .63)): show("lit qubit's whole loss after 9 pulses, %s" % chip, *[loss(x, tick) for x in r])
show('two rings', *[ln(v) / ln(1710) for v in (143, 58, 405)]); show('half-tone against main note', *[1 + ln(v) / ln(2) for v in (.346, .227, .441)])
d = (.0243, .0179, .0364, .0138, .0169, .0191, .0196); f = [-1 / ln(1 - x) for x in d]; print('   pulses per energy fade, seven chips: %.0f to %.0f' % (min(f), max(f)))
print('   marrakesh, 27 pulses, two days: %.3f apart at the stated length, %.3f at the measured' % (.801 - .785, .822 - .818)); seen.update(('0.016', '0.004', '27', '72'))
print('   one 4 ms cut in a ring\'s own cycles: pitch times 4 ms, 0.29 to 1.03 (h2/ah30_det_out.txt)')

def tally(rows): return {k: sum(r[2] == k for r in rows) for k in ('ours', 'own', 'maker', 'none')}
chip = [r for r in MAP if r[0][0] == 'c' and r[2] != '-']; sky = [r for r in MAP if r[0][0] == 's' and r[2] != '-']
print('4. chip: %d kinds of clock, tick %s, measured apart in %d' % (len(chip), tally(chip), sum(r[3] == 'yes' for r in chip)))
print('   sky: %d kinds of clock, tick %s, measured apart in %d (%s)' % (len(sky), tally(sky), sum(r[3] == 'yes' for r in sky), ', '.join(r[0] for r in sky if r[3] == 'yes')))

flow = lambda rows, i: ', '.join('%s %d' % (k, sum(r[i] == k for r in rows)) for k in dict.fromkeys(r[i] for r in rows))
print('   which way the light flows: chip %s | sky %s' % (flow(chip, 6), flow(sky, 6))); print('   can it push what it times: chip %s | sky %s' % (flow(chip, 7), flow(sky, 7)))

page = open(H + '/TIME_LEDGER.md', encoding='utf-8').read() if os.path.exists(H + '/TIME_LEDGER.md') else ''
page = re.sub(r'\bF\d+[a-z]?\b|\bAH\d+\b|\bC\d+\b|\bh2/\S+|\S+\.(?:md|tsv|txt|py)\b|\b(?:GRS|GX|XTE J|H|MAXI J|Swift J|GW|M|NGC)\s?[\d.+_-]+|`[^`]*`', ' ', page)
left = sorted({x for x in re.findall(r'(?<![\w.])\d[\d,]*\.\d+', page) if x not in seen and x.rstrip('0') not in seen})
print('5. decimals on the page that no check above printed or matched: %s' % (' '.join(left) or 'none'))
print('ALL HOLD' if not bad else 'FIX: ' + ' | '.join(bad)); sys.exit(1 if bad else 0)
