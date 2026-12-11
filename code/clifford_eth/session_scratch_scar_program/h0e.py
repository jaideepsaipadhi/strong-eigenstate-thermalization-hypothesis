import numpy as np
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (9,11):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  d=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
  U=kronall(K,L)*d[None,:]; W=np.linalg.matrix_power(U,2*L); Pi=kronall(X,L)
  print(L,'U0^(2L) = -X^L :',np.allclose(W,-Pi,atol=1e-8))
