# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
Q = [('arXiv:astro-ph/9708171', r'1996 Oct 15 1509.2206 1537.2051 no detection'), ('arXiv:astro-ph/0112044', r'The length \(or depth, as longer also means deeper\) of the State C interval determines the strength of the radio emission'), ('arXiv:astro-ph/0112044', r'the length only determines the strength of the radio emission'), ('arXiv:astro-ph/0112044', r'50371 I-41-00 314'), ('arXiv:astro-ph/9708171', r'1996 Oct 26 1152.1806 1530.1830 QPO: Fig. 5b'), ('arXiv:astro-ph/9708171', r'1996 Nov 14 1505.1740 1334.1838 20 mJy for 30 min')]
F = dict(zip(('arXiv:astro-ph/9708171', 'arXiv:astro-ph/0112044'), sys.argv[1:]))
for n, q in Q:
    h = [(i + 1, m.group(0)) for i, p in enumerate(pymupdf.open(F[n])) for m in re.finditer(q, re.sub(r'(\w)- (\w)', r'\1\2', re.sub(r'\s+', ' ', p.get_text())))]
    print('%s page %s: "%s"' % (n, h[0][0] if h else '?', h[0][1] if h else 'NOT FOUND ' + q))
print('radio 15:37 to 20:51 is', (20 * 60 + 51) - (15 * 60 + 37), 'minutes; the dip at day 50371.909143 starts', '%d:%02d' % divmod(int(.909143 * 1440), 60), 'and lasts 712 s, so it starts', int(.909143 * 1440) - (20 * 60 + 51), 'minutes after the radio stopped')
print('day 50381 is 25 October 1996 (the table prints 26; the X-ray hours fit the 25th): its longest and slowest dip, 1958 s down to 2.88, ran 15:15 to 15:48, all of it watched. The table prints the radio start as 1530, but figure 5 of the same paper starts it at 13:58, figure 3a of arXiv:astro-ph/0112044 runs 13:58 to 20:07, and that paper prints 206 minutes of overlap where a 15:30 start allows 156 at most, so 1530 is a misprint')
print('day 50401 is 14 November 1996: its four dips ran between 15:04 and 17:37, all inside the radio hours')
print('day 50706 is 15 September 1997: figure 3g plots radio from 0.62628 to 0.72423 of the day, read from the drawn lines in the file; our slowest dip, 4.11, came at 0.921, which is %.1f hours after the plotted radio stops' % ((0.921 - 0.724) * 24))
print('radio hours drawn in figure 3 of arXiv:astro-ph/0112044 for two more days, as parts of a day: 50698 from 0.60000 to 1.04999, cut by the frame at both ends; 51342 from 1.00492 to 1.14983. The longest and slowest dips of both days fall inside. So six of the 19 days could be checked: 50371, 50381, 50401, 50698, 50706 and 51342; four keep their numbers')
