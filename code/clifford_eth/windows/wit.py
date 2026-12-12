import sys,os
sys.argv=['x',os.environ['CIRC'],'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
for w in sys.argv[3:] if False else os.environ['WORDS'].split(','):
  x=Bs(vec(0,w));seen=[]
  while x not in seen: seen.append(x);x=D(x,0)
  i=seen.index(x);print(w,'c_ring(q) on D0 cycle any nonzero:',any(f(st)[1] for st in seen[i:]),'cycle len',len(seen)-i)
