import sys
exec(open('dw2.py').read().split('for w in')[0])
w=int(sys.argv[3])
B=np.array(window_basis(0,w)).T
M=B.conj().T@np.array([U(U(B[:,i])) for i in range(B.shape[1])]).T   # T_w in window basis (sites 0..w-1)
pv=pair/np.linalg.norm(pair)
def edgefid(vec,a):  # fidelity of window sites (a,a+1) with beta, vec on w qubits
  v=np.moveaxis(vec.reshape([2]*w),[a,a+1],[0,1]).reshape(4,-1); v=v/np.linalg.norm(v)
  return np.real(np.vdot(pv,(v@v.conj().T)@pv))
m=(w-1)//2
for k in range(1,m+2):
  Mk=np.linalg.matrix_power(M,k); u,s,vh=np.linalg.svd(Mk); r=np.sum(s>1e-10)
  rng=u[:,:r]
  print('k',k,'rank',r,'edge fid (0,1),(w-2,w-1) min over range basis:',
        round(min(edgefid(rng[:,i],0) for i in range(r)),6),round(min(edgefid(rng[:,i],w-2) for i in range(r)),6))
print('eig of M^m restricted check: ||M^{m+1}-(i/2)M^m||=',np.linalg.norm(np.linalg.matrix_power(M,m+1)-0.5j*np.linalg.matrix_power(M,m)))
ev=np.linalg.eigvals(M); print('nonzero eigs',np.round(ev[np.abs(ev)>1e-9],6))
Mm=np.linalg.matrix_power(M,m); 
for lam in ev[np.abs(ev)>1e-9][:1]: print('||M^{m+1}-lam M^m||',np.linalg.norm(M@Mm-lam*Mm))
