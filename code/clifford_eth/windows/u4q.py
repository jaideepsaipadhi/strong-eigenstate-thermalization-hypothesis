import sys
sys.argv=['x','four_layer_window5_circuit','1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
for s0,w in ((0,'X'),(0,'Z'),(1,'X'),(1,'Z')):
  s=Bs(vec(s0,w));vals=[];seen={}
  x=s
  for a in range(0,60):
    if a>=2: vals.append(f(x)[2])
    if x in seen: per=(seen[x],a);break
    seen[x]=a;x=D(x,0)
  print('site',s0,w,'ring value at n=2q, a=2..:',vals,'| D0-orbit enters cycle',per)
print('--- all states on D0 cycles:')
for s0,w in ((0,'X'),(0,'Z'),(1,'X'),(1,'Z')):
  x=Bs(vec(s0,w));seen=[]
  while x not in seen: seen.append(x);x=D(x,0)
  i=seen.index(x);print(s0,w,'cycle values f[2]:',[f(st)[2] for st in seen[i:]],'pre-cycle:',[f(st)[2] for st in seen[:i]])
