import numpy as np, sys
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
from scipy.optimize import minimize_scalar
for L in (3,5,7,9):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  ising=sum(sg[j]*sg[(j+1)%L] for j in range(L)); mag=sg.sum(0); KL=kronall(K,L); c=(-1j)**L
  def f(h):
    U=KL*np.exp(-1j*(np.pi/4*ising+h*mag))[None,:]
    ev=np.linalg.eigvals(U@U); return np.min(np.abs(ev-c))
  hs=np.linspace(0,np.pi,1201 if L<9 else 401); vals=np.array([f(h) for h in hs])
  zeros=[]
  for i in range(1,len(hs)-1):
    if vals[i]<vals[i-1] and vals[i]<vals[i+1] and vals[i]<0.05:
      r=minimize_scalar(f,bounds=(hs[i-1],hs[i+1]),method='bounded',options={'xatol':1e-12})
      if r.fun<1e-7: zeros.append(round(r.x/np.pi,6))
  print(f'L={L}: h/pi where P(h)!=0 in [0,pi): {sorted(set(zeros))}',flush=True)
