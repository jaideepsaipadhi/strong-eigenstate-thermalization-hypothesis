import numpy as np, itertools, sys
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j])
SW=np.eye(4)[[0,2,1,3]];CZ=np.diag([1,1,1,-1]);iSW=SW@np.diag([1,1j,1j,1])
P1={(0,0):I,(1,0):X,(1,1):Y,(0,1):Z}
def pm(x,z): return P1[(x,z)]
def table(V):  # map (x1,z1,x2,z2) -> image under V^dag P V
  T={}
  for x1,z1,x2,z2 in itertools.product([0,1],repeat=4):
    M=V.conj().T@np.kron(pm(x1,z1),pm(x2,z2))@V
    for a,b,c,d in itertools.product([0,1],repeat=4):
      Q=np.kron(pm(a,b),pm(c,d))
      if abs(abs(np.trace(Q.conj().T@M))/4-1)<1e-9: T[(x1,z1,x2,z2)]=(a,b,c,d)
  return T
def layer(x,z,tab,start,L):
  x=x.copy();z=z.copy()
  for j in range(start,L,2):
    k=(j+1)%L; a=tab[(x[j],z[j],x[k],z[k])]; x[j],z[j],x[k],z[k]=a
  return x,z
def orbit(x,z,Veven,Vodd,L,T):
  te,to=table(Veven),table(Vodd); out=[]
  for t in range(T):
    out.append(np.concatenate([x,z]))
    x,z=layer(x,z,to,1,L); x,z=layer(x,z,te,0,L)
  return np.array(out,dtype=np.uint8)
def anti(O,L):
  x=O[:,:L].astype(np.int32);z=O[:,L:].astype(np.int32)
  return ((x@z.T + z@x.T)%2).astype(bool)
def clique_cover(A):  # greedy partition into anticommuting cliques -> rigorous bound m
  rem=list(range(len(A)));m=0
  while rem:
    c=[rem[0]]
    for v in rem[1:]:
      if all(A[v,u] for u in c): c.append(v)
    rem=[v for v in rem if v not in c]; m+=1
  return m
def comm_set(A):  # greedy commuting set -> lower bound on theta
  best=0
  for s in range(0,len(A),max(1,len(A)//20)):
    c=[s]
    for v in range(len(A)):
      if v!=s and all(not A[v,u] for u in c): c.append(v)
    best=max(best,len(c))
  return best
