import sys
exec(open('dw3b.py').read().split("ev,V=")[0])
n=(w+1)//2
Vs=Q.copy()
for _ in range(2*n): Vs=np.array([U(Vs[:,i]) for i in range(Vs.shape[1])]).T
print('w',w,'U^%d'%(2*n),np.round(np.linalg.svd(Q.conj().T@Vs,compute_uv=False)[:3]**2,5))
