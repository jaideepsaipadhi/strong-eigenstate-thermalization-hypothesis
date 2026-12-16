import sys;sys.path.insert(0,'.')
from lin import *
rows="""0,1 2 1 1
-2,-1,1 1,2 0,1 -1,0,1
1 1,2 -2,-1,0,1 -1,2
-2,0,1 2 -2,1 0,1""".split('\n')
M=[[frozenset(int(e) for e in c.split(',')) if c!='-' else Z for c in r.split()] for r in rows]
print('4-layer:',analyse(M,B=12))
