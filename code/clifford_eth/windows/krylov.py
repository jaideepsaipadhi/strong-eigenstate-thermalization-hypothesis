import pickle,sympy as sp
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
y=sp.symbols('y')
A=sp.Matrix(4,4,lambda r,c: sum(y**e for e in M[r][c]))
def vecp(p):
  v=[0]*4
  for i,ch in enumerate(p):
    cell,q=divmod(i,2)
    if ch in 'XY': v[q]+=y**cell
    if ch in 'ZY': v[2+q]+=y**cell
  return sp.Matrix(v)
def P2(e): return sp.Poly(sp.expand(e*y**80),y,modulus=2)
def Kv(p):
  v=vecp(p);cols=[v]
  for _ in range(3): cols.append((A*cols[-1]).applyfunc(sp.expand))
  K=P2(sp.Matrix.hstack(*cols).det())
  while K.eval(0)==0 and not K.is_zero: K=sp.Poly(sp.quo(K.as_expr(),y),y,modulus=2)
  return K
# ring orbit rank over F2
def ring_rank(p,n):
  def vec(p):
    v=[0]*4
    for i,ch in enumerate(p):
      cell,q=divmod(i,2);cell%=n
      if ch in 'XY': v[q]^=1<<cell
      if ch in 'ZY': v[2+q]^=1<<cell
    return v
  rot=lambda x,e: ((x<<(e%n))|(x>>(n-e%n)))&((1<<n)-1)
  def step(w): 
    out=[]
    for r in range(4):
      a=0
      for c in range(4):
        for e in M[r][c]: a^=rot(w[c],e)
      out.append(a)
    return out
  basis={};w=vec(p);r=0
  for t in range(4*n+2):
    x=w[0]|(w[1]<<n)|(w[2]<<2*n)|(w[3]<<3*n)
    while x:
      h=x.bit_length()-1
      if h in basis: x^=basis[h]
      else: basis[h]=x;r+=1;break
    w=step(w)
  return r
for p in ():
  K=Kv(p); fac=sp.factor_list(K.as_expr(),modulus=2)[1]
  print(p,'K_v deg',K.degree(),'factors',[(sp.Poly(f,y).degree(),m) for f,m in fac])
  mism=0
  for n in range(3,80,2):
    g=sp.gcd(K,sp.Poly(y**n-1,y,modulus=2))
    pred_full=(g.degree()==0); r=ring_rank(p,n)
    if pred_full!=(r==4*n): mism+=1
  print('   odd n<80: prediction (r=4n iff gcd(K_v,y^n-1)=1) mismatches:',mism,flush=True)
print('---')
K=Kv('XZ')
for n in range(3,40,2):
  g=sp.gcd(K,sp.Poly(y**n-1,y,modulus=2)); print(n,g.degree(),ring_rank('XZ',n),4*n)
