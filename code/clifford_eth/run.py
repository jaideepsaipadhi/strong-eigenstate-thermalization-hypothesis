import sys;sys.path.insert(0,'/tmp/th');from orb import *
circ={'V0':(np.kron(H@S,H@S)@SW@CZ,)*2,
      'VaVb':((np.kron(I,S@H))@iSW,(np.kron(S@H,S@H))@iSW)}
obs={'X0':[(0,1,0)],'Z0':[(0,0,1)],'Y0':[(0,1,1)],
     'Z0Z1':[(0,0,1),(1,0,1)],'X0X1':[(0,1,0),(1,1,0)],'Z0X1':[(0,0,1),(1,1,0)],'X0Y1':[(0,1,0),(1,1,1)],
     'Z0Z1Z2':[(0,0,1),(1,0,1),(2,0,1)],'X0Z1X2':[(0,1,0),(1,0,1),(2,1,0)]}
for cname,(Ve,Vo) in circ.items():
  print('==',cname)
  for L in (64,128,256):
    T=L//2; row=[]
    for on,sp in obs.items():
      x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
      for j,a,b in sp: x[(j+4)%L]=a; z[(j+4)%L]=b
      O=orbit(x,z,Ve,Vo,L,T);A=anti(O,L)
      m=clique_cover(A);c=comm_set(A)
      row.append(f"{on}:m={m},comm>={c},bnd={np.sqrt(m/T):.3f}")
    print(' L',L,'T',T);print('   '+' | '.join(row))
