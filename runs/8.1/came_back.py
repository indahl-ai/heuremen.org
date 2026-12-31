# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys
import pymupdf

def pages(path):
    out = []
    for p in pymupdf.open(path):
        t = p.get_text().replace('\ufb01', 'fi').replace('\ufb02', 'fl').replace('\ufb00', 'ff')
        out.append(re.sub(r'\s+', ' ', t).replace('- ', ''))
    return out

def say(name, book, page, lines):
    print('arXiv:%s, page %d:' % (name, page))
    for l in lines:
        m = re.search(l, book[page - 1])
        print('   "%s"' % m.group(0) if m else '   NOT FOUND ' + l)

A, B = pages(sys.argv[1]), pages(sys.argv[2])
print('GX 339-4, near-infrared against X-rays')
say('0909.3283', A, 5, [r'leading back to the hard-state correlation. The fluxes then decline following the same path as the rising phase',
                        r'only five points .from the 2002 outburst. at fluxes below Fbreak belong to a rising phase'])
say('0909.3283', A, 6, [r'2002 rise', r'2007 decay', r'share the same correlation track',
                        r'two parallel correlation tracks in the radio/X-ray correlation during the 2002 and 2004 outburst of GX 339-4',
                        r'correspond to a single track for the rise and a single track for the decay'])
print('XTE J1550-564 in 2000, near-infrared')
say('1002.3729', B, 4, [r'the peak of the jet flux in H-band is very similar on the hard state decline compared to on the hard state rise'])
say('1002.3729', B, 5, [r'The NIR jet peaked at almost identical flux levels', r'at the same time the X-ray flux was already fading',
                        r'the NIR jet does not rise to the same flux level on the hard state decline'])
