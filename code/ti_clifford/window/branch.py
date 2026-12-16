import sys;sys.argv=["x"]
exec(open("spec.py").read().split("random.seed(7)")[0]); _cp=charpoly
from fractions import Fraction
N=14
def qadd(p,q):
  r=dict(p)
  for k,v in q.items():
    r[k]=r.get(k,0)^v
    if not r[k]: del r[k]
  return r
def pmul2(p,q):
  r={}
  for (a1,b1) in p:
    for (a2,b2) in q:
      k=(a1+a2,b1+b2)
      if k[0]+k[1]<=N: r[k]=r.get(k,0)^1
  return {k:1 for k,v in r.items() if v}
def ppow(p,e):
  r={(0,0):1}
  for _ in range(e): r=pmul2(r,p)
  return r
def oneplus(var,e):  # (1+var)^e, var 'a' or 'b'; truncated
  base={(0,0):1,((1,0) if var=='a' else (0,1)):1}
  if e>=0: return ppow(base,e)
  inv={((k,0) if var=='a' else (0,k)):1 for k in range(N+1)}
  return ppow(inv,-e)
def localD(cp):
  deg=len(cp)-1;g={}
  for i,c in enumerate(cp):   # det(tI+M)=sum cp_i t^i ; D(x,y)=det(I+xM)=sum cp_i x^{deg-i}
    xs=oneplus('a',deg-i)
    ys={}
    for e in c: ys=qadd(ys,oneplus('b',e))
    g=qadd(g,pmul2(xs,ys))
  return g
def subst(g,u_is,k):   # change u -> u + v^k where (u,v) = coordinates; represent g in (u,v) exps
  r={}
  for (i,j) in g:
    # u^i v^j -> (u+v^k)^i v^j
    t=ppow({(1,0):1,(0,k):1},i)
    r=qadd(r,{(a,b+j):1 for (a,b) in t if a+b+j<=N})
  return r
def branches(g,depth=0):
  if not g: return '?'
  # lower Newton polygon edges
  pts=sorted(g);mn={}
  for i,j in pts: mn[i]=min(mn.get(i,99),j)
  hull=[]
  for i in sorted(mn):
    p=(i,mn[i])
    while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-2][0])>=(p[1]-hull[-2][1])*(hull[-1][0]-hull[-2][0]): hull.pop()
    hull.append(p)
  # first edge from u-axis side: points with smallest j ... use edge ending at min i
  total=0
  for A,B in zip(hull,hull[1:]):
    on=[(i,j) for (i,j) in g if (j-A[1])*(B[0]-A[0])==(B[1]-A[1])*(i-A[0]) and A[0]<=i<=B[0]]
    # edge poly in z: exponents of u along edge
    di=B[0]-A[0];dj=A[1]-B[1];gg=__import__('math').gcd(di,dj);step=di//gg
    zs=sorted(set((i-A[0])//step for i,j in on))
    L=gg
    sq=all(z%2==0 for z in zs) and L%2==0
    if sq and depth<6 and dj%(L)==0 and di//L==1 and (dj//L)%1==0:
      # square edge u^L + c v^(m L)...: try u -> u + v^(dj//di) style substitution when slope integral
      k=dj//di
      g2=subst({(i,j):1 for (i,j) in g},None,k)
      return branches(g2,depth+1)
    total+=len(zs)-1 if not sq else -100
  return total if total>=0 else 'square-edge(undetermined)'
def run(seed,Ds):
  random.seed(seed)
  for D in Ds:
    Mx=circuit(D);cp=charpoly(Mx)
    R=set()
    for c in cp: R^=set(c)
    if not R: continue
    # multiplicity of (y+1)
    g=localD(cp)
    print(f"  s{seed} D{D}: local g at (x,y)=(1,1): min total degree {min(a+b for a,b in g) if g else None}; branch estimate {branches(g)}")
run(7,(12,12,16,16,20,20));run(11,(16,20,20));run(23,(12,16,16,20))
