import sys
exec(open('dw3b.py').read().split("ev,V=")[0])
print('rank',r,'of',2**L)
Vs=Q.copy()
for t in range(1,13):
  Vs=np.array([U(Vs[:,i]) for i in range(Vs.shape[1])]).T
  if t%2==0 or t==1: print('U^%d'%t,np.round(np.linalg.svd(Q.conj().T@Vs,compute_uv=False)[:3]**2,5),flush=True)
