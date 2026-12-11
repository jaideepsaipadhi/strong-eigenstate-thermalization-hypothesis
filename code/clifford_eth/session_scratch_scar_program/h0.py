import numpy as np
from collections import Counter
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (3,5,7,9,11):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  d=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
  U=kronall(K,L)*d[None,:]
  W=U@U; c=(-1j)**L
  ev=np.linalg.eigvals(W)/c
  ang=np.round(np.angle(ev)/(2*np.pi)*48)%48   # in units of 2pi/48
  cnt=Counter(ang.astype(int))
  # order of W up to phase
  P=np.eye(2**L,dtype=complex); order=None
  for k in range(1,200):
    P=P@W
    if np.allclose(P,P[0,0]*np.eye(2**L),atol=1e-8): order=k;break
  print(f'L={L} eigenphases of U0^2/(-i)^L in units 2pi/48: {sorted(cnt.items())}  order of U0^2 up to phase: {order}')
