# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
for khz,one_wait,one_pulse in((227.0,-178,-80),(2087.0,-164,-76)):
    d=abs(one_pulse-one_wait); k=khz/1000; s=d/360/k; print('link %d turns a second: change %d degrees, by time alone %.1f microseconds, %.0f%% of a pulse of 2.176'%(khz*1000,d,s,100*s/2.176))
print('IBM from 6 November: 997000 turns a second. Waits used: 2.2, 4.4, 7.4, 8.7 and 17.7 microseconds')
