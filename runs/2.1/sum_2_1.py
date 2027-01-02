# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re,os
h=t=0
for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'every_2_1.txt')):
    m=re.match(r'(\w+) inside (\d+) of (\d+)',l)
    if m: print(l.strip());
    if m and m[1]!='phoenix': h+=int(m[2]); t+=int(m[3])
print('every neighbor in, six processors: %d of %d within 5%%'%(h,t))
