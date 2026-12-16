import sys;sys.argv=["x"]
exec(open("spec.py").read().split("random.seed(11)")[0])
import sympy as sp
Y=sp.symbols('y')
def order(f):
  for P in range(1,3000):
    if sp.rem(sp.Poly(Y**P-1,Y,modulus=2),f).is_zero: return P
info=[("p*=2 ring P=6,2"),("additive only"),("p*=2 ring P=6,6"),("additive only"),("p*=0"),("p*=2 P=2")]
random.seed(11)
for D,inf in zip((16,20,20),["p*=1 ring P=2","additive (P=1)","p*=1 ring P=8"]):
  Mx=circuit(D);cp=charpoly(Mx)
  R=set()
  for c in cp: R^=set(c)   # t=1: sum of all t-coefficients
  if not R: print(f"D{D}: R(y)=0 identically [{inf}]");continue
  lo=min(R);f=sp.Poly(sum(Y**(e-lo) for e in R),Y,modulus=2)
  facs=sp.factor_list(f.as_expr(),modulus=2)[1]
  out=[(sp.degree(h,Y),m,order(sp.Poly(h,Y,modulus=2))) for h,m in facs if h!=Y]
  print(f"D{D} [{inf}]: deg R={sp.degree(f,Y)}; factors (deg,mult,root order): {out}",flush=True)
