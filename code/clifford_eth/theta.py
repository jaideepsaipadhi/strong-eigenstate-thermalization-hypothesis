import sys;sys.path.insert(0,'/tmp/th');from orb import *;import cvxpy as cp,time
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
def theta(A):
  n=len(A);B=cp.Variable((n,n),symmetric=True)
  iu=np.argwhere(np.triu(A,1))
  cons=[B>>0,cp.trace(B)==1]+([B[iu[:,0],iu[:,1]]==0] if len(iu) else [])
  p=cp.Problem(cp.Maximize(cp.sum(B)),cons);p.solve(solver='CLARABEL');return p.value
obs={'X0':[(0,1,0)],'Z0':[(0,0,1)],'Z0Z1':[(0,0,1),(1,0,1)],'X0X1':[(0,1,0),(1,1,0)],'Z0X1':[(0,0,1),(1,1,0)],'Z1Z2':[(1,0,1),(2,0,1)],'Z0Z1Z2':[(0,0,1),(1,0,1),(2,0,1)]}
for T in (16,32,64,128):
  L=4*T;row=[];t0=time.time()
  for on,sp in obs.items():
    x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
    for j,a,b in sp:x[(j+2*T)%L]=a;z[(j+2*T)%L]=b
    th=theta(anti(orbit(x,z,Va,Vb,L,T),L))
    row.append(f"{on}:{th:.2f}({np.sqrt(th/T):.3f})")
  print('T',T,' '.join(row),f'[{time.time()-t0:.0f}s]',flush=True)
