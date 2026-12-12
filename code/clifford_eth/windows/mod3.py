import os,pickle
exec(open('/tmp/cl/oddchk.py').read().split("for x in NONE:")[0])
def span_of(vs):
  piv={}
  for v in vs: span_add(piv,v)
  return piv
for x in NONE[:2]:
  v=tov(x);seen={v};fr=[v]
  while fr:
    z=fr.pop()
    for Dm in (D0,D1):
      w=apply(Dm,z)
      if w not in seen: seen.add(w);fr.append(w)
  piv=span_of(list(seen));B=list(piv.values());dim=len(B)
  # matrices of D0,D1 on span in basis B
  def coords(w):
    # solve w as combo of B
    rows=[(b,1<<i) for i,b in enumerate(B)];pv={}
    for a,c in rows:
      while a:
        h=a.bit_length()-1
        if h in pv: pa,pc=pv[h];a^=pa;c^=pc
        else: pv[h]=(a,c);break
    a=w;c=0
    while a:
      h=a.bit_length()-1;pa,pc=pv[h];a^=pa;c^=pc
    return c
  M0=[coords(apply(D0,b)) for b in B];M1=[coords(apply(D1,b)) for b in B]
  def mat(Mc): return [[(Mc[j]>>i)&1 for j in range(dim)] for i in range(dim)]
  import numpy as np
  A0=np.array(mat(M0));A1=np.array(mat(M1))
  def order(A):
    P=np.eye(dim,dtype=int)
    for k in range(1,50):
      P=(P@A)%2
      if (P==np.eye(dim,dtype=int)).all(): return k
    return None
  print(os.environ['CIRC'],'reachable states',len(seen),'module dim',dim,'| order(D0)',order(A0),'order(D1)',order(A1),'| D0=',A0.tolist(),'D1=',A1.tolist())
