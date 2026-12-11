import numpy as np
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex)
K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (3,5,7,9):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  out=[]
  for h in (0,np.pi/8,np.pi/4,np.pi/2,0.37,1.1,0.05):
    d=np.exp(-1j*(np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L))+h*sg.sum(0)))
    U=kronall(K,L)@np.diag(d); c=(-1j)**L
    ev=np.linalg.eigvals(U@U); out.append(int(np.sum(np.abs(ev-c)<1e-7)))
  print('L',L,' dim P at h=0,pi/8,pi/4,pi/2,0.37,1.1,0.05:',out)
