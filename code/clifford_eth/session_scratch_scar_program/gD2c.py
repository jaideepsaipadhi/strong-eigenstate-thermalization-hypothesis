import sys,numpy as np
src=open('gD2.py').read(); exec(src.split("rng=np.random")[0])
rng=np.random.default_rng(1); hits=[]
for r in range(8):
  res=minimize(cost,rng.normal(size=8*Dd*Dd),method='L-BFGS-B',options={'maxiter':500})
  if res.fun<1e-6: hits.append(res.x)
x=hits[1]; N=build(x)
# split N^{ab} (2x2 bond) into A^a (2 x k) B^b (k x 2) via SVD of reshaped (a,l)x(b,r)
T4=np.zeros((2,2,2,2),complex)
for a in (0,1):
  for b in (0,1): T4[a,:,b,:]=N[(a,b)]
Mx=T4.transpose(1,0,2,3).reshape(4,4)  # (l,a)x(b,r)
u,s,vh=np.linalg.svd(Mx); k=np.sum(s>1e-8*s[0]); print('inner bond',k,'sv',np.round(s,4))
A=(u[:,:k]*np.sqrt(s[:k])).reshape(2,2,k).transpose(1,0,2)  # A[a] l x k
B=(np.sqrt(s[:k])[:,None]*vh[:k]).reshape(k,2,2).transpose(1,0,2)  # B[b] k x r
No={(b,a):(1j)**(-(b^a))*B[b]@A[a] for b in (0,1) for a in (0,1)}
def fac(Nt):
  return np.linalg.norm(Nt[1,1]-Nt[1,0]@np.linalg.pinv(Nt[0,0])@Nt[0,1])/np.linalg.norm(Nt[1,1])
Ne={(a,b):(1j)**(-(a^b))*N[(a,b)] for a in (0,1) for b in (0,1)}
print('even-blocking ClassD fac err',round(fac(Ne),4),' odd-blocking fac err',round(fac(No),4),' cond odd N00',round(np.linalg.cond(No[0,0]),2))
