import sys;sys.argv=["x"]
exec(open("spec.py").read().split("random.seed(7)")[0])
import sympy as sp
from fractions import Fraction
Y=sp.symbols('y')
def order(f):
  P=1
  while P<5000:
    if sp.rem(sp.Poly(Y**P-1,Y,modulus=2),f).is_zero: return P
    P+=1
  return None
random.seed(7);pst=[(2,6),(1,1),(2,6),(1,1),(0,None),(2,2)]
for D,ps in zip((12,12,16,16,20,20),pst):
  Mx=circuit(D);cp=charpoly(Mx);deg=len(cp)-1
  pts={}
  for j in range(deg+1):
    for e in cp[deg-j]: pts[e]=min(pts.get(e,99),j)
  E=sorted(pts);hull=[]
  for e in E:
    p=(e,pts[e])
    while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-2][0])>=(p[1]-hull[-2][1])*(hull[-1][0]-hull[-2][0]): hull.pop()
    hull.append(p)
  out=[]
  for a,b in zip(hull,hull[1:]):
    sl=Fraction(b[1]-a[1],b[0]-a[0])
    on=[e for e in E if (pts[e]-a[1])*(b[0]-a[0])==(b[1]-a[1])*(e-a[0]) and a[0]<=e<=b[0]]
    g=(b[0]-a[0])//sl.denominator if sl!=0 else b[0]-a[0]
    # edge poly in z = y^{den}
    den=sl.denominator
    f=sp.Poly(sum(Y**((e-a[0])//den) for e in on),Y,modulus=2)
    facs=sp.factor_list(f.as_expr(),modulus=2)[1]
    out.append((str(sl),[(sp.degree(h,Y),m,order(sp.Poly(h,Y,modulus=2))) for h,m in facs if sp.degree(h,Y)>0 and h!=Y]))
  print(f"D{D} p*={ps[0]} period={ps[1]}: edges (slope, [(factor deg, mult, root order)]) {out}",flush=True)
