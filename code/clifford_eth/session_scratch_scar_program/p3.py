import numpy as np
X=np.array([[0,1],[1,0]],complex);I2=np.eye(2)
def run(h):
  F=np.diag([np.exp(-1j*h),np.exp(1j*h)]);K=(I2-1j*X)/np.sqrt(2);G=K@F
  zz=lambda: np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1])))
  D=zz(); Iin=np.kron(D,I2)@np.kron(I2,D)
  e={1:np.array([1,1])/np.sqrt(2),-1:np.array([1,-1])/np.sqrt(2)}
  eq=lambda a: np.array([1,np.exp(1j*a)])/np.sqrt(2)
  G3=np.kron(np.kron(G,G),G); best=0
  for E in (1,-1):
    for Ep in (1,-1):
      R=(np.cos(np.pi/4)*I2+1j*E*np.sin(np.pi/4)*X)@K
      for a in np.linspace(0,2*np.pi,721):
        al=eq(a); mu=F.conj().T@e[Ep]; be=F.conj().T@e[E]
        lhs=Iin@np.kron(np.kron(e[E],G@mu),R@F@al)
        rhs=G3@Iin.conj().T@np.kron(np.kron(al,mu),be)
        best=max(best,abs(np.vdot(rhs,lhs)))
  return best
for h in (0.3,0.7,1.1,1.4): print(h,'max overlap',round(run(h),6))
