import sys;sys.path.insert(0,'/tmp/th');from orb import *
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
L=48;c=24
def s(v): return ''.join('IXZY'[v[j]+2*v[L+j]] for j in range(L))
x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8);x[c]=1;x[c+1]=1;z[c+1]=1
O=orbit(x,z,Va,Vb,L,9)
for t in range(9): print(t,s(O[t]))
# compare with single-site orbits
for nm,(xx,zz) in [('X0',((c,),())),('Y1',((c+1,),(c+1,)))]:
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j in xx:x[j]=1
  for j in zz:z[j]=1
  P=orbit(x,z,Va,Vb,L,9);print(nm);[print(' ',t,s(P[t])) for t in range(5)]
