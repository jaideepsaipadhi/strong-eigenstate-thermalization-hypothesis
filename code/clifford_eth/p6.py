import sys;sys.path.insert(0,'/tmp/th');from orb import *
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
T=1100;L=4*T+8
for on,sp in [('Z0Z1',[(0,0,1),(1,0,1)]),('X0',[(0,1,0)]),('Z0',[(0,0,1)])]:
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j,a,b in sp:x[j+2*T]=a;z[j+2*T]=b
  O=orbit(x,z,Va,Vb,L,T).astype(np.int64)
  a=(O[0,:L]@O[:,L:].T+O[0,L:]@O[:,:L].T)%2
  print(on)
  for p in range(1,25):
    ks=[k for k in range(1,(T-1)//p+1) if not a[p*k]]
    if len(ks)<((T-1)//p)//3: print('  p',p,'fails at k=',ks[:20],len(ks),'/',(T-1)//p)
  print('  6k bits:',''.join(str(a[6*k]) for k in range(1,(T-1)//6+1)))
