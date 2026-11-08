# Finite ring: dynamical Lie algebra of {Sx,Sy,Sz, sum ZXZ, sum ZYZ}; is sum ZZ inside? also associative algebra check.
import numpy as np, sys
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1])
def site(ops,L):
    r=np.eye(1)
    for j in range(L): r=np.kron(r,ops.get(j,I))
    return r
def ts(pat,L): return sum(site({(j+i)%L:p for i,p in enumerate(pat)},L) for j in range(L))
if __name__=='__main__':
  for L in map(int,sys.argv[1:]):
      G=[ts([X],L),ts([Y],L),ts([Z],L),ts([Z,X,Z],L),ts([Z,Y,Z],L)]
      basis=[];  # orthonormal basis of real span of anti-Hermitian i*H
      def add(H):
          v=H.reshape(-1).copy()
          for b in basis: v=v-np.vdot(b,v)*b
          n=np.linalg.norm(v)
          if n>1e-8*max(1,np.linalg.norm(H)): basis.append(v/n); return True
          return False
      els=[g for g in G if add(g)]
      i=0
      while i<len(els):
          for j in range(i):
              C=1j*(els[i]@els[j]-els[j]@els[i])
              if add(C): els.append(C)
          i+=1
          if len(els)>3000: break
      def inspan(H):
          v=H.reshape(-1); r=v-sum(np.vdot(b,v)*b for b in basis); return np.linalg.norm(r)<1e-6*np.linalg.norm(v)
      print(f"L={L}: Lie dim {len(els)}; sumZZ in: {inspan(ts([Z,Z],L))}; Heisenberg in: {inspan(ts([X,X],L)+ts([Y,Y],L)+ts([Z,Z],L))}",flush=True)
