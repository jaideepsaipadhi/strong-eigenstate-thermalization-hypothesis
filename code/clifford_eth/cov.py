import sys;sys.path.insert(0,'/tmp/th');from orb import *;import networkx as nx,time
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
Tm=1024;L=4*Tm+8
for on,sp in [('Z0Z1',[(0,0,1),(1,0,1)]),('X0',[(0,1,0)]),('Z0',[(0,0,1)]),('Z0Z1Z2',[(0,0,1),(1,0,1),(2,0,1)])]:
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j,a,b in sp:x[j+2*Tm]=a;z[j+2*Tm]=b
  O=orbit(x,z,Va,Vb,L,Tm).astype(np.int64)
  a=(O[0,:L]@O[:,L:].T+O[0,L:]@O[:,:L].T)%2   # Toeplitz: anticommute iff a[|t-s|]
  out=[]
  for T in (64,128,256,512,1024):
    idx=np.arange(T);A=a[np.abs(idx[:,None]-idx[None,:])].astype(bool);np.fill_diagonal(A,False)
    Gc=nx.from_numpy_array((~A)&~np.eye(T,dtype=bool))
    k=max(nx.coloring.greedy_color(Gc,strategy='DSATUR').values())+1
    out.append(f"T{T}:m={k}({np.sqrt(k/T):.3f})")
  print(on,' '.join(out),flush=True)
