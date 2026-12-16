import sys;sys.argv=["x"]
src=open("jordan.py").read().split('print("seed 7")')[0]
exec(src)
def rankn(A,f):
  A=[r[:] for r in A];n=len(A);rk=0
  for c in range(len(A[0])):
    p=next((i for i in range(rk,n) if A[i][c]),None)
    if p is None: continue
    A[rk],A[p]=A[p],A[rk];iv=pinv(A[rk][c],f)
    A[rk]=[pmulm(x,iv,f) for x in A[rk]]
    for i in range(n):
      if i!=rk and A[i][c]:
        mm=A[i][c];A[i]=[x^pmulm(mm,y,f) for x,y in zip(A[i],A[rk])]
    rk+=1
  return rk
def lmulS(a,b):
  r=set()
  for x in a:
    for y in b: r^={x+y}
  return frozenset(r)
def matmulL(A,B):
  n=len(A);k=len(B[0])
  return [[frozenset(__import__('functools').reduce(lambda u,v:u^set(v),[lmulS(A[i][t],B[t][j]) for t in range(len(B))],set())) for j in range(k)] for i in range(n)]
J=[[frozenset() for _ in range(4)] for _ in range(4)]
for i in range(2): J[i][2+i]=frozenset({0});J[2+i][i]=frozenset({0})
random.seed(7)
circs=[circuit(D) for D in (12,12,16,16,20,20)]
M1=circs[4]   # s7 D20 #1: R=(y+1)^4 * f16 (order 257)
Minv_star=matmulL(matmulL(J,M1),J)   # (M1^{-1})^* = J M1 J
for Sdesc,S in [("S=E00",[[frozenset({0}) if (i,j)==(0,0) else frozenset() for j in range(4)] for i in range(4)]),
                ("S=E00+E11",[[frozenset({0}) if i==j and i<2 else frozenset() for j in range(4)] for i in range(4)]),
                ("S=y+1/y at 00",[[frozenset({1,-1}) if (i,j)==(0,0) else frozenset() for j in range(4)] for i in range(4)])]:
  C=matmulL(M1,S)
  M=[[M1[i][j] for j in range(4)]+[C[i][j] for j in range(4)] for i in range(4)]+[[frozenset()]*4+[Minv_star[i][j] for j in range(4)] for i in range(4)]
  # factor f16 of R1 from earlier
  cp=charpoly(M1);R=set()
  for c in cp: R^=set(c)
  lo=min(R);fpoly=sp.Poly(sum(Y**(e-lo) for e in R),Y,modulus=2)
  for h,mult in sp.factor_list(fpoly.as_expr(),modulus=2)[1]:
    hp=sp.Poly(h,Y,modulus=2)
    if hp.degree()<2: continue
    f=int(''.join(str(int(c)%2) for c in hp.all_coeffs()),2)
    yi=pinv(2,f)
    def ev(Sx):
      r=0
      for e in Sx:
        t=1
        for _ in range(abs(e)): t=pmulm(t,2 if e>0 else yi,f)
        r^=t
      return r
    A=[[ev(M[i][j])^(1 if i==j else 0) for j in range(8)] for i in range(8)]
    A1=[[ev(M1[i][j])^(1 if i==j else 0) for j in range(4)] for i in range(4)]
    print(f"{Sdesc}: factor deg {hp.degree()} (self-recip {hp.all_coeffs()==hp.all_coeffs()[::-1]}): corank base {4-rankn(A1,f)}, corank coupled {8-rankn(A,f)}")
