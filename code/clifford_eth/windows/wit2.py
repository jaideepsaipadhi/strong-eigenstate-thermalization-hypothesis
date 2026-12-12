import sys,os
sys.argv=['x',os.environ['CIRC'],'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
for s0w in os.environ['WORDS'].split(','):
  s0,w=int(s0w[0]),s0w[1:]
  x=Bs(vec(s0,w));seen=[]
  while x not in seen: seen.append(x);x=D(x,0)
  i=seen.index(x);print(s0,w,'c_ring(q) on D0 cycle any nonzero:',any(f(st)[1] for st in seen[i:]),'cycle len',len(seen)-i)
