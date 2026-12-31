# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Prints the lines findings 8.1, 8.2, 8.5 and 8.12 lean on, from other teams' papers. Give it a folder holding the PDFs from arXiv, named by their number, and the unpacked source of 1303.2551, whose table 2 is not in the PDF.
Usage: python3 quotes.py FOLDER        (needs pymupdf)"""
import sys,re,os,pymupdf
W=sys.argv[1]
def page(a,p):
    t=pymupdf.open(os.path.join(W,a+'.pdf'))[p-1].get_text()
    for x,y in(('ﬁ','fi'),('ﬂ','fl'),('ﬀ','ff'),('−','-'),('–','-'),('∼','~')): t=t.replace(x,y)
    return re.sub(r'\s+',' ',t)
sq=lambda s:re.sub(r'[\s-]','',s)
def say(a,p,*L):
    t=sq(page(a,p))
    for q in L: print('arXiv:%s page %d: %s "%s"'%(a,p,'' if sq(q) in t else 'NOT FOUND',q))
print(__doc__)
print('FOR 8.12')
say('1211.1600',1,'The jet luminosity could appear brighter (up to a factor 2) during the decay compared to the rise for a given X-ray luminosity')
say('1211.1600',10,'The difference between the rise and decay tends to lower at fainter X-ray fluxes','in normalisation if we fix the slope to the value obtained for the full sample')
say('2601.13360',12,'we exclude from the correlation plot (Figure 12) both 2020 (April - October 2020) and 2021 (May - December 2021) decays')
print('FOR 8.12 AND 8.1')
say('1807.06984',6,'we cannot be sure if we indeed see a hysteresis','or just a change in the shape of the correlation')
print('FOR 8.5')
say('2307.04622',2,'25 Apr 2016 (MJD 57503)','27 Apr 2016 (MJD 57505)','21 Mar 2019 (MJD 58563)')
say('2307.04622',3,'we picked out the ones that showed the presence of QPOs in their power density spectrum')
say('2307.04622',4,'It shows HFQPO at ~70 Hz, while no QPO is seen in the lower frequency region','in the frequency range 10-110 Hz')
t=page('2307.04622',6); i=t.find('LH State (Obs. 7)'); r=re.findall(r'(?<=\s)(3[2-9]|40) (\d\.\d\d)\+',t[i:])
print('arXiv:2307.04622 page 6, table 3, 21 March 2019: %d stretches, beats a second'%len(r),' '.join(b for a,b in r),'| lowest',min(b for a,b in r),'highest',max(b for a,b in r))
print('FOR 8.1 AND 8.2')
say('2002.08399',5,'MJD 52458- 52463','limiting the duration of the flare to < 5 days','7-8 Hz','yielding a radio upper limit of < 3 mJy at 843 MHz','consistent with a compact jet')
say('2002.08399',7,'it is plausible that the compact jet switched on when the source crossed the jet line')
say('2509.06487',3,'sometimes with an intermittent weak, unclassified QPO around 18 Hz')
say('2509.06487',6,'the only other example')
print('FOR 8.1: arXiv:1303.2551, table 2, in the source file only. Radio in mJy, 5.5 and 9 GHz')
for l in open(os.path.join(W,'herschel_v5.tex'),encoding='latin1'):
    if re.match(r'2011 (Jan|Feb. (6|9|13))',l): print('  ',re.sub(r'\s+',' ',l.replace('$','').replace('\\pm','+/-')).strip())
