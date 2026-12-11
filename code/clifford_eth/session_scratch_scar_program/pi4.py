import numpy as np
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (3,5,7,9,11):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  for h in (np.pi/4,np.pi/8):
    U=kronall(K,L)*np.exp(-1j*(np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L))+h*sg.sum(0)))[None,:]
    ev=np.linalg.eigvals(U@U); print(f'L={L} h={h/np.pi:.3f}pi: dim P = {np.sum(np.abs(ev-(-1j)**L)<1e-7)}',flush=True)
