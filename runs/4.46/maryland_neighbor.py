# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
d=pymupdf.open(sys.argv[1]); t=[re.sub(r'\s+',' ',p.get_text()) for p in d]
for pg,q,top,T1 in((190,'A3',.05,69),(192,'A1',.03,51)):
    D=d[pg-1].get_drawings(); box=max((x['rect'] for x in D if x.get('color')==(0,0,0) and x['rect'].width>290 and 150<x['rect'].height<220),key=lambda r:r.height); L=max((x['rect'] for x in D if x['type']=='fs' and x['rect'].width>100),key=lambda r:r.width)
    print('\nqubit %s, pulsed qubit A2. Axis box'%q,[round(v,1) for v in box],'typical lifetime',T1)
    seen=set()
    for x in D:
        r=x['rect']; f=x.get('fill')
        if f and 2<r.width<8 and abs(r.width-r.height)<.5:
            cx,cy=(r.x0+r.x1)/2,(r.y0+r.y1)/2; ms=-1+13*(cx-box.x0)/box.width; g=top*(box.y1-cy)/box.height; k=(round(ms,1),round(g,4))
            leg=L.contains(r)
            if not leg and k not in seen: seen.add(k); print('  color %s  %.1f ms after: added loss rate %.4f per microsecond, lifetime about %.0f microseconds'%([round(c,2) for c in f],ms,g,1/(1/T1+g)))
print()
for p,w in((188,'I sent microwave signals at slightly higher powers at the resonant frequencies of the other resonators, and did not observe T1 decrease'),(189,'physically separated by about 2 mm'),(189,'there was no direct continuous path for quasiparticles to diffuse'),(189,'(20 dBm, compared to 6 dBm from Fig. 6.7)'),(190,'was likely due to quasiparticles recombining into phonons near'),(191,'there was a direct galvanic path')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
print('20 against 6 dBm is %.0f times the power'%10**1.4)
