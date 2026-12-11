import sys;sys.path.insert(0,'/tmp/th');from orb import *
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
T=260;L=4*T+8
for on,sp in [('Z0Z1',[(0,0,1),(1,0,1)]),('Z0X1',[(0,0,1),(1,1,0)]),('X0',[(0,1,0)]),('Z0',[(0,0,1)]),('Z0Z1Z2',[(0,0,1),(1,0,1),(2,0,1)])]:
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j,a,b in sp:x[j+2*T]=a;z[j+2*T]=b
  O=orbit(x,z,Va,Vb,L,T);A=anti(O[:1],L)[0] if False else ((O[0,:L].astype(int)@O[:,L:].T.astype(int)+O[0,L:].astype(int)@O[:,:L].T.astype(int))%2)
  D=[d for d in range(1,T) if A[d]]
  print(on,'anticommuting lags d:',D[:60],'... count',len(D),'/',T-1)
  print('  bits 0..127:',''.join(map(str,A[:128])))
