import numpy as np, sys
h=float(sys.argv[1]); n=int(sys.argv[2])
e=lambda t: np.exp(1j*t); s2=np.sqrt(2); c,s=np.cos,np.sin
uR=e(-2*h)*np.diag([e(4*h),e(-4*h),1,1])
uL=e(-2*h)*np.array([[c(2*h),1j*s(2*h),0,0],[1j*s(2*h),c(2*h),0,0],[0,0,e(2*h),0],[0,0,0,e(6*h)]])
Q=0.5*np.array([[1,-e(2*h),-1j*s2*s(h)*e(3*h),s2*c(h)*e(-3*h)],[-1,-e(2*h),s2*c(h)*e(3*h),-1j*s2*s(h)*e(-3*h)],[0,s2,1,e(-6*h)],[s2,0,e(4*h),-e(-2*h)]])
D=4
# site tensors: P[a] (D x 2D), R[b] (2D x D)
P=np.zeros((2,D,2*D),complex); R=np.zeros((2,2*D,D),complex)
for a in (0,1):
  P[a][:,a*D:(a+1)*D]=np.linalg.matrix_power(uL,a)
for b in (0,1):
  for cc in (0,1):
    R[b][cc*D:(cc+1)*D,:]=0.5*(1j)**(cc^b)*Q@np.linalg.matrix_power(uR,b)
X=np.array([[0,1],[1,0]],complex); G=(np.eye(2)-1j*X)/s2@np.diag([e(-h),e(h)])
z=np.array([1,-1])
O=np.zeros((2,2,2,2),complex)  # O[kin,kout,s,t]
for k in (0,1):
  for t in (0,1):
    for s_ in (0,1): O[k,t,s_,t]=G[s_,t]*np.exp(-1j*np.pi/4*z[k]*z[t])
O2=np.einsum('absu,cdut->acbdst',O,O).reshape(4,4,2,2)  # two layers: first applied = lower (t->u), second u->s
def T(ket,bra,mpo=True):
  # ket[t] (l x r), bra[s]; returns transfer matrix (lb*m*lk) x (rb*m*lk)
  if mpo:
    M=np.einsum('sab,klst,tcd->akcbld',bra.conj(),O2,ket)
    sh=M.shape; return M.reshape(sh[0]*sh[1]*sh[2],sh[3]*sh[4]*sh[5])
  M=np.einsum('sab,scd->acbd',bra.conj(),ket); sh=M.shape; return M.reshape(sh[0]*sh[1],sh[2]*sh[3])
def env(mpo):
  Ed=T(P,P,mpo)@T(R,R,mpo); M=np.eye(Ed.shape[0])
  for _ in range(n): M=M@Ed
  return M
basis=[]
for s_ in (0,1):
  for a in range(D):
    for b in range(D):
      Wt=np.zeros((2,D,D),complex); Wt[s_,a,b]=1; basis.append(Wt)
EnvU=env(True); Env0=env(False)
A=np.array([[np.trace(T(basis[j],basis[i],True)@EnvU) for j in range(32)] for i in range(32)])
Gm=np.array([[np.trace(T(basis[j],basis[i],False)@Env0) for j in range(32)] for i in range(32)])
# normalize: ratio of scales via a reference: use covering-like? use generalized eig of (A, Gm) up to global scale: fix by requiring max|eig| of Gm^-1 A for random? instead compute both env without normalization differences:
Tm=np.linalg.solve(Gm,A)
ev=np.linalg.eigvals(Tm); ev=ev[np.argsort(-np.abs(ev))]
a=np.abs(ev); print(f"h={h} n={n}: #|eig|~0.5:",np.sum(np.abs(a-0.5)<1e-4)," max dev",np.max(np.abs(a[np.abs(a-0.5)<1e-2]-0.5)) if np.any(np.abs(a-0.5)<1e-2) else None," next",np.round(np.sort(a)[::-1][:20],4))
