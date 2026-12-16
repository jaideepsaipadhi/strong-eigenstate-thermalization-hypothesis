import sys;sys.argv=["x"]
exec(open("spec.py").read().split("random.seed(7)")[0])
import sympy as sp
Y=sp.symbols('y')
def pmod(a,f):
  df=f.bit_length()-1
  while a and a.bit_length()-1>=df: a^=f<<(a.bit_length()-1-df)
  return a
def pmulm(a,b,f):
  r=0
  while b:
    if b&1: r^=a
    b>>=1;a=pmod(a<<1,f)
  return pmod(r,f)
def pinv(a,f):
  # extended euclid over F2[y]
  r0,r1,s0,s1=f,a,0,1
  while r1:
    q=0;r=r0
    while r and r.bit_length()>=r1.bit_length():
      sh=r.bit_length()-r1.bit_length();q^=1<<sh;r^=r1<<sh
    r0,r1=r1,r;
    # s = s0 - q*s1
    t=0;qq=q;ss=s1;k=0
    while qq:
      if qq&1: t^=ss<<k
      qq>>=1;k+=1
    s0,s1=s1,s0^t
  return pmod(s0,f)
def rank(A,f):
  A=[r[:] for r in A];n=len(A);rk=0
  for c in range(n):
    p=next((i for i in range(rk,n) if A[i][c]),None)
    if p is None: continue
    A[rk],A[p]=A[p],A[rk];iv=pinv(A[rk][c],f)
    A[rk]=[pmulm(x,iv,f) for x in A[rk]]
    for i in range(n):
      if i!=rk and A[i][c]:
        m=A[i][c];A[i]=[x^pmulm(m,y,f) for x,y in zip(A[i],A[rk])]
    rk+=1
  return rk
def matmul(A,B,f): return [[ (lambda s: s)( __import__('functools').reduce(lambda u,v:u^v,[pmulm(A[i][k],B[k][j],f) for k in range(4)],0)) for j in range(4)] for i in range(4)]
def order(fp):
  for P in range(1,3000):
    if sp.rem(sp.Poly(Y**P-1,Y,modulus=2),fp).is_zero: return P
def run(seed,Ds,info):
  random.seed(seed)
  for D,inf in zip(Ds,info):
    Mx=circuit(D);cp=charpoly(Mx);R=set()
    for c in cp: R^=set(c)
    if not R: print(f"  D{D} [{inf}]: R==0");continue
    lo=min(R);fpoly=sp.Poly(sum(Y**(e-lo) for e in R),Y,modulus=2)
    res=[]
    for h,mult in sp.factor_list(fpoly.as_expr(),modulus=2)[1]:
      hp=sp.Poly(h,Y,modulus=2)
      if hp.degree()<1 or h==Y: continue
      f=int(''.join(str(int(c)%2) for c in hp.all_coeffs()),2)
      yi=pinv(2 if f!=3 else 1,f) if f!=3 else 1
      def ev(S):
        r=0
        for e in S:
          if e>=0: t=1;[None for _ in range(0)];
          t=1
          for _ in range(abs(e)): t=pmulm(t, 2 if e>0 else yi, f)
          r^=t
        return r
      A=[[ev(Mx[i][j])^(1 if i==j else 0) for j in range(4)] for i in range(4)]
      r1=rank(A,f);A2=matmul(A,A,f);r2=rank(A2,f);A4=matmul(A2,A2,f);r4=rank(A4,f)
      res.append((hp.degree(),mult,order(hp),f"rk(I+M)={r1},rk^2={r2},rk^4={r4}",'JORDAN' if r2<r1 else 'ss'))
    print(f"  D{D} [{inf}]: {res}",flush=True)
print("seed 7");run(7,(12,12,16,16,20,20),["ring 6,2","none","ring 6,6","none","none","ring 2"])
print("seed 11");run(11,(16,20,20),["ring 2","none","ring 8"])
