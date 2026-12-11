import sys;sys.path.insert(0,'/tmp/th');from orb import *
V0=np.kron(H@S,H@S)@SW@CZ
L=32
for name,sp in [('Z0Z1',[(4,0,1),(5,0,1)]),('Z1Z2',[(5,0,1),(6,0,1)]),('X0X1',[(4,1,0),(5,1,0)])]:
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j,a,b in sp:x[j]=a;z[j]=b
  O=orbit(x,z,V0,V0,L,12)
  print(name)
  for t,v in enumerate(O[:6]):
    s=''.join('IXZY'[v[j]+2*v[L+j]] for j in range(L));print('  t',t,s)
# exact ED: max eigenstate <Z0Z1> on small ring
def full(V,L):
  U=np.eye(2**L,dtype=complex)
  def lay(start):
    M=np.array([[1]]);
    G=np.eye(2**L,dtype=complex)
    for j in range(start,L,2):
      k=(j+1)%L
      if k==0:  # wrap gate: permute
        perm=list(range(1,L))+[0]
        Vt=V.reshape(2,2,2,2)
        G2=np.eye(1)
      ops=None
    return None
