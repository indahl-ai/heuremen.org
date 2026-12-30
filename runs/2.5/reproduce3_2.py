# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys; sys.dont_write_bytecode = True
import score3_time as s
name, load, kgl, primary, Ns, blind = s.SETS[int(sys.argv[1])]
s.show('VERDICT ' + name, s.judge(load(), kgl, primary, primary), primary)
