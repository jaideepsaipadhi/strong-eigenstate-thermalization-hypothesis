import sys,random,numpy as np;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
import lin, sympy as sp
from sympy.abc import t
src=open('lin.py').read().split("def analyse")[1]
src="def an2"+src.replace("return dict(n=n,dinv=dinv,dK=dK,dKVinv=dim_inter(C,Vinv,dinv))","return D0,D1,Vinv,dinv")
exec(src,lin.__dict__)
def basis(A):
  A=A.T.copy()%2;r=0
  for c in range(A.shape[1]):
    p=[i for i in range(r,A.shape[0]) if A[i,c]]
    if not p: continue
    A[[r,p[0]]]=A[[p[0],r]]
    for i in range(A.shape[0]):
      if i!=r and A[i,c]: A[i]^=A[r]
    r+=1
  return A[:r].T
def solve(Bm,y):  # Bm n x k full col rank; find z with Bm z = y over F2
  n,k=Bm.shape;M=np.hstack([Bm,y.reshape(-1,1)]).astype(np.uint8)%2;r=0;piv=[]
  for c in range(k):
    p=[i for i in range(r,n) if M[i,c]]
    if not p: continue
    M[[r,p[0]]]=M[[p[0],r]]
    for i in range(n):
      if i!=r and M[i,c]: M[i]^=M[r]
    piv.append(c);r+=1
  z=np.zeros(k,dtype=np.uint8)
  for i,c in enumerate(piv): z[c]=M[i,k]
  return z
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 3)
done=0
while done<5:
  D=random.choice((12,16));Mx=circuit(D);out=lin.an2(Mx)
  if out is None: continue
  D0,D1,V,d=out
  Bv=basis(V)
  A=np.array([solve(Bv,(D0.astype(int)@Bv[:,j])%2) for j in range(Bv.shape[1])]).T
  I=np.eye(A.shape[0],dtype=int);P=(A.astype(int)+I)%2;Q=I.copy();ks=[]
  for k in range(1,8):
    Q=(Q@P)%2;ks.append(A.shape[0]-lin.gf2rank(Q.astype(np.uint8)))
  print("  dim ker (D0+1)^k, k=1..7:",ks)
  for name,X in (("D0",A),):
    cp=sp.Poly(sp.Matrix(A.astype(int)).charpoly(t).as_expr(),t,modulus=2)
    fac=sp.factor_list(cp.as_expr(),modulus=2)[1]
    print(f"D{D} dimVinv={Bv.shape[1]}: charpoly of D0|Vinv factors (degree^mult): "+" ".join(f"{sp.degree(f,t)}^{e}" for f,e in fac),flush=True)
  done+=1
