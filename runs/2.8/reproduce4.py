# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys; sys.dont_write_bytecode = True
import score4 as s
print('\n'.join(s.job((int(sys.argv[1]), int(sys.argv[2])))[1]))
