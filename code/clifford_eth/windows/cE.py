import sys,itertools
sys.argv=['x','four_layer_window5_circuit','1']
exec(open('/tmp/cl/bexc_all.py').read().split("summ=Counter()")[0].replace("circ=sys.argv[1];KK=int(sys.argv[2])\nsys.argv=['x',circ,'1']",""))
# valuation offset via u-adic: reuse val.py machinery but with gen M (mirror convention!) -> compute rank on rings directly instead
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
from collections import Counter as Cn
tab=Cn()
for k in range(6,10):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;ok=True
      for n in range(1,256):
        x=step(x)
        if n%4==0 and form(v,x): ok=False;break
      if not ok: continue
      r_,ns=counts(D(D(Bs(v),0),0),12);E=r_[-1]
      q=64;rk=ring_rank(w,s0,q)
      tab[(E,rk-2*q)]+=1
print('(exceptions E, rank-2q on 64-cell ring):',dict(tab))
