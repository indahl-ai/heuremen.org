# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json, re, sys
L = [x for x in json.load(open(sys.argv[1])) if x['night'] in ('52482', '52483')]
E = [(m.group(1), float(m.group(2)), int(m.group(3)), float(m.group(4))) for m in re.finditer(r'(50125-01-0[45]-0\d)G?\s+ends day (524\d\d\.\d+) \|\s+(\d+) s.*?lowest (\d+\.\d+) a second', open(sys.argv[2]).read())]
hm = lambda d: '%02d:%02d' % divmod(int((d % 1) * 1440), 60)
print('theirs, arXiv:astro-ph/0510061, tables 1 and 4: dip 10, 27 Jul 07:30, 2.7 | dip 11, 27 Jul 10:24, 2.7 | dip 12, 28 Jul 06:57, 3.1')
print('ours, dips of 900 s or more, infrared off the curve of arXiv:astro-ph/0501624, figure 2, the curve their flares come from')
for o, end, s, low in E:
    if s < 900: continue
    m = [x for x in L if x['obs'].startswith(o) and abs((x['t1'] - x['t0']) - s) <= 15 and abs(x['shots'].get('infrared', {}).get('low', 0) - low) < .02]
    for x in m[:1]: print('  %s Jul 2002, observation %s, starts %s, lowest %.2f a second, flare %.1f with error %.1f, %s' % ('27' if end < 52483 else '28', o, hm(end - s / 86400), low, x['shots']['infrared']['own'], x['shots']['infrared']['sc'], x['flare']))
