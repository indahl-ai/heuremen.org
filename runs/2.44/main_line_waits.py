# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
TABLE={'beryllium':(234.86,5.52e8),'magnesium':(285.21,4.91e8),'calcium':(422.67,2.18e8),'strontium':(460.73,2.01e8),'radium':(482.59,1.770e8),'barium':(553.55,1.190e8)}
S=lambda w,a:1.4992e-16*(10*w)**2*3*a
ca=lambda lg:3*(4227.918**2)/(6.6702e15*10**lg)*1e9
NEW={'calcium':(ca(.23884),.0004*ca(.23884)),'strontium':(5.216,(.006**2+.013**2)**.5)}
SRC={'calcium':'arXiv:2105.10534, page 17','strontium':'arXiv:2501.07395, page 1'}
for k,(t,e) in NEW.items():
    w,a=TABLE[k]; print('%s: table %.2f nanoseconds, strength %.2f. Newer %.2f, error %.3f, strength %.2f (%s)'%(k,1e9/a,S(w,a),t,e,S(w,1e9/t),SRC[k]))
wait={k:NEW[k][0] if k in NEW else 1e9/a for k,(w,a) in TABLE.items()}
print('barium by its main line alone is %.2f; the page prints 8.38, which counts its side ways down too (second_check_2)'%wait['barium'])
st={k:S(TABLE[k][0],1e9/t) for k,t in wait.items()}
print('waits, fastest light to slowest: '+', '.join('%s %.2f'%x for x in wait.items()))
print('strengths: '+', '.join('%s %.2f'%x for x in st.items()))
print('from %.2f (%s) to %.2f (%s)'%(min(st.values()),min(st,key=st.get),max(st.values()),max(st,key=st.get)))
rise=lambda d:all(x<y for x,y in zip(list(d.values()),list(d.values())[1:]))
print('longer at every step with the table alone: %s'%rise({k:1e9/a for k,(w,a) in TABLE.items()}))
for m in(-3,0,3): print('longer at every step with the newer two moved by %+d errors: %s'%(m,rise({k:t+m*NEW[k][1] if k in NEW else t for k,t in wait.items()})))

mg,mgerr,c,cerr,sr=4.4,.2,.425,.010,.021
print('faint line, thousandths of a second: magnesium %.1f (error %.1f), calcium %.3f (error %.3f), strontium %.3f. Shorter at every step: %s'%(mg,mgerr,c,cerr,sr,mg-3*mgerr>c+3*cerr and c-3*cerr>sr))
