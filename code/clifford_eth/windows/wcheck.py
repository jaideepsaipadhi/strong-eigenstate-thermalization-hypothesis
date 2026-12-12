import os,pickle
exec(open('/tmp/cl/linpump.py').read().split("DP=mpow")[0])
d,out,physrow=pickle.load(open('/tmp/cl/linpump_%s.pkl'%os.environ['CIRC'],'rb'))
rows=[r[0] for r in out]
# find w in V_inv coords with all rows.w=0, w!=0 : brute 2^d too big; solve nullspace
import numpy as np
A=np.array([[ (r>>i)&1 for i in range(d)] for r in rows],dtype=np.uint8)
m=A.shape[0];aug=A.copy();piv=[];rr=0
for c in range(d):
  p=[i for i in range(rr,m) if aug[i,c]]
  if not p: continue
  aug[[rr,p[0]]]=aug[[p[0],rr]]
  for i in range(m):
    if i!=rr and aug[i,c]: aug[i]^=aug[rr]
  piv.append(c);rr+=1
free=[c for c in range(d) if c not in piv][0]
wc=np.zeros(d,dtype=np.uint8);wc[free]=1
for k,c in enumerate(piv): wc[c]=aug[k,free]
w=0
for i in range(d):
  if wc[i]: w^=Vinv[i]
x=tup(w);print('w physical (CT R0 =0):',0 not in x[0])
orb=[x]
for _ in range(P if False else 3000):
  z=D(orb[-1],0)
  if z==x: break
  orb.append(z)
print('w D0-cycle length',len(orb))
def inQ(z,K=150):
  S=ext([set(c) for c in z],K);return all(0 not in s for s in S)
print('some cycle state in Q (CT R_k=0, k<150):',any(inQ(z) for z in orb[:50]))
