import numpy as np
rng=np.random.default_rng(7); L=10; R=2
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
def haar_nz0():
  # random SU(2) with n_z=0: M Z M^dag in xy-plane: M = Rz(a) * Rx(pi/2) * Rz(b)
  a,b=rng.uniform(0,2*np.pi,2)
  Rz=lambda t: np.diag([np.exp(-1j*t/2),np.exp(1j*t/2)]); Rx=np.array([[1,-1j],[-1j,1]])/np.sqrt(2)
  return Rz(a)@Rx@Rz(b)
idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
phase=-np.pi/4*sum(sg[j]*sg[(j+R)%L] for j in range(L))
f=rng.normal(size=(L,2,2))*3  # arbitrary range-(R-1)=1... use 2-body f_j(Z_j,Z_{j+1}) strong disorder
b=(1-sg)//2
phase+= -sum(f[j][b[j],b[(j+1)%L]] for j in range(L))
Ms=[haar_nz0() for _ in range(L)]
def U(v):
  v=(np.exp(1j*phase)*v).reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(Ms[j],v,axes=([1],[j])),0,j)
  return v.reshape(-1)
def op1(o,j):
  M=np.array([[1]],complex)
  for k in range(L): M=np.kron(M,o if k==j else I2)
  return M
Um=np.array([U(e) for e in np.eye(2**L)]).T
print('n_z check:',[round(np.trace(Z@M@Z@M.conj().T).real/2,12) for M in Ms[:3]])
for t in range(1,5):
  Ut=np.linalg.matrix_power(Um,t); mx=0
  for A in (X,Y,Z):
    for B in (X,Y,Z):
      Bt=Ut@op1(B,4)@Ut.conj().T   # Heisenberg U O U^dag as in paper
      for x in range(L):
        Ax=op1(A,x); mx=max(mx,abs(np.trace(Ax.conj().T@Bt))/2**L)
  print('t',t,' max_{A,B,x} |tau(A_x U^t B_4 U^-t)| =',round(mx,6))
