import numpy as np
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]);I=np.eye(2)
def op(d,L):
    r=1
    for j in range(L): r=np.kron(r,d.get(j,I))
    return r
Jx,Jy,Jz,hz=1.3,0.4,-0.7,0.9;L=8
c=np.sqrt((Jy-Jz)/(Jx-Jz));th=np.arccos(c);hx=np.tan(th)*(hz-2*(Jx-Jz)*c)
H=sum(Jx*op({j:X,(j+1)%L:X},L)+Jy*op({j:Y,(j+1)%L:Y},L)+Jz*op({j:Z,(j+1)%L:Z},L)+hx*op({j:X},L)+hz*op({j:Z},L) for j in range(L))
for s in [1,-1]:
  v=np.array([np.cos(th/2),s*np.sin(th/2)]);psi=1
  for j in range(L):psi=np.kron(psi,v)
  Hp=H@psi;e=np.vdot(psi,Hp).real;print(s,np.linalg.norm(Hp-e*psi),e/L)
