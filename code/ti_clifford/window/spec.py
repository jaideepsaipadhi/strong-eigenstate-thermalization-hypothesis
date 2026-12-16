import sys,random,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
# Laurent poly over F2 as frozenset/set of exponents (xor semantics)
def lmul(a,b):
  r=set()
  for x in a:
    for y in b: r^={x+y}
  return r
def padd(p,q):
  n=max(len(p),len(q));return [ (p[i] if i<len(p) else set())^(q[i] if i<len(q) else set()) for i in range(n)]
def pmul(p,q):
  r=[set() for _ in range(len(p)+len(q)-1)]
  for i,a in enumerate(p):
    if not a: continue
    for j,b in enumerate(q):
      if b: r[i+j]^=lmul(a,b)
  return r
def charpoly(M):
  A=[[ [set(M[i][j])] + ([{0}] if i==j else []) for j in range(4)] for i in range(4)]  # entry M_ij + t*delta  (char poly det(tI+M) = det(tI-M) mod 2)
  tot=[set()]
  for perm in itertools.permutations(range(4)):
    p=[{0}]
    for i in range(4): p=pmul(p,A[i][perm[i]])
    tot=padd(tot,p)
  while len(tot)>1 and not tot[-1]: tot.pop()
  return tot
def divmod_line(c,L,a):  # divide by t^L + y^a
  c=[set(x) for x in c];q=[set() for _ in range(max(len(c)-L,1))]
  for d in range(len(c)-1,L-1,-1):
    if c[d]:
      q[d-L]^=c[d];c[d-L]^={e+a for e in c[d]};c[d]=set()
  return q,not any(c[:L])
random.seed(7)
for D in (12,12,16,16,20,20):
  Mx=circuit(D);cp=charpoly(Mx);found=[]
  for L in range(1,13):
    for a in range(-6*L*2,6*L*2+1):
      if L>1 and __import__('math').gcd(L,abs(a))!=1: continue  # primitive lines only
      c=cp;mult=0
      while True:
        q,ok=divmod_line(c,L,a)
        if not ok or len(c)<=L: break
        mult+=1;c=q
      if mult: found.append((L,a,mult))
  print(f"D{D}: deg_t={len(cp)-1}; rational-line components t^L=y^a (L,a,mult): {found}",flush=True)
