import random,numpy as np
from collections import Counter
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
random.seed(7)
def matpow_apply(Mq,vec,n,q):
  w=vec[:]
  for _ in range(n): w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
  return w
def rank2(Mx):
  Mx=[r[:] for r in Mx]; r=0; n=len(Mx); c=len(Mx[0])
  for col in range(c):
    piv=next((i for i in range(r,n) if Mx[i][col]),None)
    if piv is None: continue
    Mx[r],Mx[piv]=Mx[piv],Mx[r]
    for i in range(n):
      if i!=r and Mx[i][col]: Mx[i]=[a^b for a,b in zip(Mx[i],Mx[r])]
    r+=1
  return r
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  if trial!=5: continue
  q=31
  Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]
  for s in (2,4,6):
    basis=[]
    for cell in range(s):
      basis.append([1<<cell,0]); basis.append([0,1<<cell])
    rng=random.Random(1); ranks=Counter()
    for _ in range(150):
      n=rng.randrange(1,1023); n2=rng.randrange(1,1023)
      if n==n2: continue
      img=[ [x^y for x,y in zip(matpow_apply(Mq,b,n,q),matpow_apply(Mq,b,n2,q))] for b in basis]
      # Gram G_ij = omega(b_i, A b_j)
      G=[[ (cm(rev(bi[0],q),Aj[1],q)^cm(rev(bi[1],q),Aj[0],q))&1 for Aj in img] for bi in basis]
      Bsym=[[G[i][j]^G[j][i] for j in range(len(G))] for i in range(len(G))]
      ranks[rank2(Bsym)]+=1
    print('s',s,'dim',2*s,'rank distribution of alternating part',sorted(ranks.items()),flush=True)
  break
