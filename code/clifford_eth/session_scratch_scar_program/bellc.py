import numpy as np, sys
from scipy.optimize import minimize
h=float(sys.argv[1]); L=12; K=int(sys.argv[2])
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
G=(I2-1j*X)/np.sqrt(2)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
zz=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
def U(v):
  v=(zz*v).reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
def apply(v,ops):
  v=v.reshape([2]*L)
  for j,o in ops: v=np.moveaxis(np.tensordot(o,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
def Vmat(t):
  a,b,c=t; return np.array([[np.cos(a)*np.exp(1j*b),-np.sin(a)*np.exp(-1j*c)],[np.sin(a)*np.exp(1j*c),np.cos(a)*np.exp(-1j*b)]])
phip=np.array([1,0,0,1])/np.sqrt(2)
def psi_of(t):
  phi=np.kron(I2,Vmat(t))@phip; s=np.ones(1,complex)
  for _ in range(L//2): s=np.kron(s,phi)
  return s,phi
def cons(t):
  s,_=psi_of(t); out=[]
  for k in range(K+1):
    for j in (0,1):
      for ops in ([(j,X)],[(j,Z),(j+1,Z)],[(j,Y),(j+1,Y)]):
        out.append(np.vdot(s,apply(s,ops)).real)
    s=U(s)
  return np.array(out)
D=np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1])))
rng=np.random.default_rng(0); sols=[]
for r in range(int(sys.argv[3])):
  res=minimize(lambda t: np.sum(cons(t)**2), rng.uniform(-3,3,3),method='BFGS')
  if res.fun<1e-12:
    _,phi=psi_of(res.x); chi=D@phi
    ent=np.linalg.svd(chi.reshape(2,2),compute_uv=False)**2
    s,_=psi_of(res.x); w=U(U(s)); 
    sols.append((round(min(ent),4), round(abs(np.vdot(s,w)),4)))
print(f'h={h} K={K}: solutions (chi min Schmidt^2, |<psi|U^2 psi>|):',sorted(set(sols)))
