"""reproduce3.py <set 0-5: A B C Efez Ekingston Emarrakesh>   Reprints the primary-N block of RESULT_3_TIME.txt. Writes nothing (the scorer's own opening is write-once)."""
import sys; sys.dont_write_bytecode = True
import score3_time as s
name, load, kgl, primary, Ns, blind = s.SETS[int(sys.argv[1])]
s.show('VERDICT ' + name, s.judge(load(), kgl, primary, primary), primary)
