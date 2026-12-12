import sys
sys.argv=['x','four_layer_window5_circuit','1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
def ringvals(s,a):  # values at n=4k, k in [0, 2^{a-2}*4)
  out=[]
  for k in range(4*2**(a-2)):
    x=s
    for i in range(a-2): x=D(x,(k>>i)&1)
    out.append(f(x)[k>>(a-2)])
  return out
for w,s0 in (('ZIXIZIYXX',1),('ZIZZYZZYX',1),('XXZXIX',1)):
  s=D(D(Bs(vec(s0,w)),0),0)
  for a in (5,6,7,8,9):
    vals=ringvals(s,a);E=[4*k for k,b in enumerate(vals) if b]
    print(w,s0,'ring 2^%d cells: #anticommuting multiples of 4 in [0,4q):'%a,len(E),'of',len(vals),E[:10],flush=True)
