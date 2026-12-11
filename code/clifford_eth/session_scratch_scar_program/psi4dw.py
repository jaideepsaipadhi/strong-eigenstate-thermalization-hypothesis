import numpy as np, sys, itertools
h=float(sys.argv[1]); n=int(sys.argv[2]); w=int(sys.argv[3]); L=2*n+w
e=lambda t: np.exp(1j*t); s2=np.sqrt(2); c,s=np.cos,np.sin
uR=e(-2*h)*np.diag([e(4*h),e(-4*h),1,1])
uL=e(-2*h)*np.array([[c(2*h),1j*s(2*h),0,0],[1j*s(2*h),c(2*h),0,0],[0,0,e(2*h),0],[0,0,0,e(6*h)]])
Q=0.5*np.array([[1,-e(2*h),-1j*s2*s(h)*e(3*h),s2*c(h)*e(-3*h)],[-1,-e(2*h),s2*c(h)*e(3*h),-1j*s2*s(h)*e(-3*h)],[0,s2,1,e(-6*h)],[s2,0,e(4*h),-e(-2*h)]])
Kt={(a,b):0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)}
D=4
X=np.array([[0,1],[1,0]],complex); G=(np.eye(2)-1j*X)/s2@np.diag([e(-h),e(h)])
idx=np.arange(2**L); bits=np.array([(idx>>(L-1-j))&1 for j in range(L)])
sg=1-2*bits
zz=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
def U(v):
  v=(zz*v).reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
# window sites 0..w-1, dimers (w+2k, w+2k+1)
M=np.zeros((2**L,D,D),complex)
for i in range(2**L):
  P=np.eye(D,dtype=complex)
  for k in range(n): P=P@Kt[(bits[w+2*k][i],bits[w+2*k+1][i])]
  M[i]=P
basis=[]
for sw in range(2**w):
  mask=np.all([bits[j]==((sw>>(w-1-j))&1) for j in range(w)],axis=0) if w>0 else np.ones(2**L,bool)
  for a in range(D):
    for b in range(D):
      v=np.zeros(2**L,complex); v[mask]=M[mask][:,b,a]; basis.append(v)
B=np.array(basis).T; Qb,R=np.linalg.qr(B); r=np.sum(np.abs(np.diag(R))>1e-9); Qb=Qb[:,:r]
T=Qb.conj().T@np.array([U(U(Qb[:,i])) for i in range(r)]).T
ev=np.sort(np.abs(np.linalg.eigvals(T)))[::-1]; sv=np.linalg.svd(T,compute_uv=False)
print(f'h={h} L={L} w={w} class dim {r}: top |eig| {np.round(ev[:6],4)}  top sv {np.round(sv[:4],4)}  ||T^k||',[round(np.linalg.norm(np.linalg.matrix_power(T,k),2),4) for k in (1,2,3,4)])
