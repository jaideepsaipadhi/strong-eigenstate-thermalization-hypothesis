import numpy as np
from ring import *
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2)
def st(r): v=Hd@np.array([r,1]); return v/np.linalg.norm(v)  # alpha|+>+beta|->, ratio r
n=0
for b in (0.05,0.3,0.6,0.75,-0.4):
  for h in (0.2,0.37,1.0,1.4):
    T=np.tan(np.pi/4-b); be=np.tan(h)*(1-T)
    for sg in (1,-1):
      x=(1j*be+sg*np.sqrt(complex(4*T-be**2)))/2; y=-T/x
      u,v=st(x),st(y); L=8; Dm=expm(-1j*np.pi/4*np.kron(Z,Z))
      A=Dm.conj().T@np.kron(v,u); psi=dimer(A,L); Uf=U(L,np.pi/4,b,h)
      ov=abs(np.vdot(psi,Uf@(Uf@psi)))
      ZZ=np.diag(np.kron(np.kron(np.eye(2**(L-2)),Z),Z)).real if False else None
      zz=np.vdot(A,np.kron(Z,Z)@A).real; pred=-(4*T-be**2)/(1+T)**2 if 4*T>be**2 else 0
      n+=1; 
      if abs(ov-1)>1e-9 or abs(zz-pred)>1e-9: print("FAIL",b,h,sg,ov,zz,pred)
print("checked",n)
