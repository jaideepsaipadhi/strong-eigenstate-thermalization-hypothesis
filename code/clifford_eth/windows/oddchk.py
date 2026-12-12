import os,pickle
exec(open('/tmp/cl/bigbox.py').read().split("# symmetric subspace")[0])
NONE=pickle.load(open('/tmp/cl/none_%s.pkl'%os.environ['CIRC'],'rb'))
par=lambda v: bin(v).count('1')&1
def dual(f,Dm): return sum(par(f&Dm[j])<<j for j in range(n))
ct0=1<<pos[(0,0)]
def dual_digits(f,nn,nd):
  for dgt in reversed([(nn>>i)&1 for i in range(nd)]): f=dual(f,D0 if dgt==0 else D1)
  return f
def span_add(piv,v):
  while v:
    h=v.bit_length()-1
    if h in piv: v^=piv[h]
    else: piv[h]=v;return True
  return False
def Z0(s):
  Z=[dict() for _ in range(s)]
  for kap in range(1,s): span_add(Z[kap],dual_digits(ct0,kap,max(kap.bit_length(),1)+4))
  # k>=1 only: seed Z0 with l_s
  span_add(Z[0],dual_digits(ct0,s,s.bit_length()+4))
  ch=True
  while ch:
    ch=False
    for kap in range(s):
      for b in (0,1):
        t=s*b+kap;kp=t//2;e=t%2
        for f in list(Z[kp].values()):
          if span_add(Z[kap],dual(f,D0 if e==0 else D1)): ch=True
  return list(Z[0].values())
for x in NONE:
  v=tov(x);res=[]
  for s in [s_ for s_ in range(3,130,2)]:
    fs=Z0(s)
    if all(par(f&v)==0 for f in fs): res.append(s)
  print(os.environ['CIRC'],'unpumped state: odd steps s with c(sk)=0 for ALL k>=1:',res,flush=True)
