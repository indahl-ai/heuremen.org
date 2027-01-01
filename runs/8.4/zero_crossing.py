# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import math
for T in (.147,.135,.159): print('wait %d milliseconds: crosses zero at %.1f flickers a second, comes back at %.1f'%(round(T*1e3),1/(2*T),1/T))
s,T=.48,.147
for f in (2.5,3.3,3.5,5,6.7,6.9): print('  at %.1f a second the late share runs %+.3f of a turn behind'%(f,math.atan2(s*math.sin(2*math.pi*f*T),1-s+s*math.cos(2*math.pi*f*T))/(2*math.pi)))
