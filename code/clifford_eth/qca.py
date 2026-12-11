import sys;sys.path.insert(0,'/tmp/th');from orb import *
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
L=40;c=10  # cell = sites (2c,2c+1)
names=['x0','z0','x1','z1']
for n,(site,isz) in zip(names,[(0,0),(0,1),(1,0),(1,1)]):
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  (z if isz else x)[2*c+site]=1
  O=orbit(x,z,Va,Vb,L,2)[1]
  terms=[]
  for j in range(L):
    for comp,arr in (('x',O[:L]),('z',O[L:])):
      if arr[j]: terms.append(f"{comp}{j%2}*x^{j//2-c}")
  print(n,'->',' + '.join(terms))
