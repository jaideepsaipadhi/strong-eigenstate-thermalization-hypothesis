import numpy as np
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (3,5,7,9,11,4,6,8):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  d=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
  W=(kronall(K,L)*d[None,:]); W=W@W/((-1j)**L)
  P=np.linalg.matrix_power(W,2*L)
  print(L,' (U0^2/(-i)^L)^(2L) = ',np.round(P[0,0],8),'* I :',np.allclose(P,P[0,0]*np.eye(2**L),atol=1e-8))
