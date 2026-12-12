import sys,itertools,time
KK=int(sys.argv[1]);circ='four_layer_window5_circuit'
sys.argv=['x',circ,'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
from collections import Counter
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
def cq(v):  # c_ring(q) on D0 cycle (all large a), and c_ring(2q)
  x0=Bs(v);seen=[]
  while x0 not in seen: seen.append(x0);x0=D(x0,0)
  i=seen.index(x0);return tuple(sorted(set(f(st)[1] for st in seen[i:])))
def ring_rank(v_word,s0,q):
  mask=(1<<q)-1;rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
  P_={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)};v=[0]*4
  for i,ch in enumerate(v_word):
    cell,qq=divmod(s0+i,2);cell%=q;x,z=P_[ch]
    if x: v[qq]^=1<<cell
    if z: v[2+qq]^=1<<cell
  basis={};w=v;r=0
  for t_ in range(4*q+2):
    xx=w[0]|(w[1]<<q)|(w[2]<<2*q)|(w[3]<<3*q)
    while xx:
      h=xx.bit_length()-1
      if h in basis: xx^=basis[h]
      else: basis[h]=xx;r+=1;break
    w=[ __import__('functools').reduce(lambda a,b:a^b,[rot(w[c],e) for c in range(4) for e in M[r_][c]],0) for r_ in range(4)]
  return r
T0=time.time();tab=Counter();bad=[]
for s0 in (0,1):
  for tt in itertools.product('IXYZ',repeat=KK):
    w=''.join(tt)
    if w[0]=='I' or w[-1]=='I': continue
    v=vec(s0,w);x=v;ok=True
    for n in range(1,256):
      x=step(x)
      if n%4==0 and form(v,x): ok=False;break
    if not ok: continue
    q=64;rk=ring_rank(w,s0,q);c1=cq(v)
    key=('r<2q' if rk<2*q else 'r>=2q',c1);tab[key]+=1
    if rk<2*q and c1!=(0,): bad.append((w,s0,rk,c1))
print('window',KK,dict(tab),'| r<2q with c_ring(q)!=0:',bad[:10],f'{time.time()-T0:.0f}s',flush=True)
