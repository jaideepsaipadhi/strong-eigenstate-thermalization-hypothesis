import sys;sys.path.insert(0,'/tmp/th');from orb import *;import time
from scipy.optimize import linprog
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
Tm=2048;L=4*Tm+8
def lagseq(sp):
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j,a,b in sp:x[j+2*Tm]=a;z[j+2*Tm]=b
  O=orbit(x,z,Va,Vb,L,Tm).astype(np.int64)
  return (O[0,:L]@O[:,L:].T+O[0,L:]@O[:,:L].T)%2
def theta_circ(a,N):
  # Cay(Z_N, D) with D={d: a[min(d,N-d)]=1}; LP over symmetric b on free lags
  free=[d for d in range(1,N//2+1) if not a[d]]   # commuting lags -> b may be nonzero
  k=np.arange(N)
  # lambda_k = b0 + sum_{d in free} c_d b_d cos(2pi dk/N), c_d=2 (1 if d=N/2)
  cols=[np.ones(N)]+[(1 if 2*d==N else 2)*np.cos(2*np.pi*d*k/N) for d in free]
  M=np.array(cols).T   # N x nvars
  # constraints: M v >=0 ; N*b0 = 1 ; maximize sum(B)=N*lambda_0 = N*M[0]v
  res=linprog(-N*M[0],A_ub=-M,b_ub=np.zeros(N),A_eq=[[N]+[0]*len(free)],b_eq=[1],bounds=[(None,None)]*M.shape[1],method='highs')
  return -res.fun
for on,sp in [('Z0Z1',[(0,0,1),(1,0,1)]),('X0',[(0,1,0)]),('Z0',[(0,0,1)]),('Z0Z1Z2',[(0,0,1),(1,0,1),(2,0,1)])]:
  a=lagseq(sp);t0=time.time();out=[]
  for N in (128,256,512,1024,2048):
    th=theta_circ(a,N);out.append(f"N{N}:{th:.1f}({np.sqrt(th/N):.3f})")
  print(on,' '.join(out),f'[{time.time()-t0:.0f}s]',flush=True)
