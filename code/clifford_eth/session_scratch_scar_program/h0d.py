import numpy as np, itertools
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
P={'I':I2,'X':X,'Y':Y,'Z':Z}
K=(I2-1j*X)/np.sqrt(2)
def kronall(ms):
  M=np.array([[1]],complex)
  for m in ms: M=np.kron(M,m)
  return M
for L in (3,5,7):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  d=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
  U=kronall([K]*L)*d[None,:]; W=np.linalg.matrix_power(U,2*L)
  for w in itertools.product('IXYZ',repeat=L):
    Q=kronall([P[c] for c in w]); om=np.trace(Q@W)/2**L
    if abs(abs(om)-1)<1e-8: print(f'L={L}: U0^(2L) = {np.round(om,6)} * {"".join(w)}'); break
