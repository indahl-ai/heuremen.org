# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
LIST = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'shut_runs.txt')
SHUT = [[x.strip() for x in l.split(' | ', 1)] for l in open(LIST) if l.strip() and l[0] != '#']
def why(path): return next((w for p, w in SHUT if p.lower() in os.path.realpath(os.fsdecode(path)).lower()), None)
def hook(event, args):
    if event == 'open' and isinstance(args[0], (str, bytes, os.PathLike)):
        w = why(args[0])
        if w: raise PermissionError('SHUT, not opened: %s is kept for %s (shut_runs.txt)' % (os.fsdecode(args[0]), w))
sys.addaudithook(hook)
if __name__ == '__main__':
    import runpy; sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')
