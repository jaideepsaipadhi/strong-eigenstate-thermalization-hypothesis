import sys;sys.argv=["x"]
exec(open("couple.py").read().split('for Sdesc')[0])
def fpow(a,e,f):
  r=1
  while e:
    if e&1: r=pmulm(r,a,f)
    a=pmulm(a,a,f);e>>=1
  return r
def nullvec(A,f):  # one nonzero kernel vector
  n=len(A);m=len(A[0]);A=[r[:] for r in A];piv=[];rk=0
  for c in range(m):
    p=next((i for i in range(rk,n) if A[i][c]),None)
    if p is None: continue
    A[rk],A[p]=A[p],A[rk];iv=pinv(A[rk][c],f);A[rk]=[pmulm(x,iv,f) for x in A[rk]]
    for i in range(n):
      if i!=rk and A[i][c]:
        mm=A[i][c];A[i]=[x^pmulm(mm,y,f) for x,y in zip(A[i],A[rk])]
    piv.append(c);rk+=1
  free=[c for c in range(m) if c not in piv][0]
  x=[0]*m;x[free]=1
  for r,c in enumerate(piv): x[c]=A[r][free]
  return x
def solve(A,b,f):
  n=len(A);m=len(A[0]);Mx=[A[i][:]+[b[i]] for i in range(n)];piv=[];rk=0
  for c in range(m):
    p=next((i for i in range(rk,n) if Mx[i][c]),None)
    if p is None: continue
    Mx[rk],Mx[p]=Mx[p],Mx[rk];iv=pinv(Mx[rk][c],f);Mx[rk]=[pmulm(x,iv,f) for x in Mx[rk]]
    for i in range(n):
      if i!=rk and Mx[i][c]:
        mm=Mx[i][c];Mx[i]=[x^pmulm(mm,y,f) for x,y in zip(Mx[i],Mx[rk])]
    piv.append(c);rk+=1
  if any(Mx[i][m] for i in range(rk,n)): return None
  x=[0]*m
  for r,c in enumerate(piv): x[c]=Mx[r][m]
  return x
def secular(Mx,hexps,r):
  f=0
  for e in hexps: f|=1<<e
  d=f.bit_length()-1;yi=pinv(2,f)
  def ev(Sx):
    t0=0
    for e in Sx:
      t=1
      for _ in range(abs(e)): t=pmulm(t,2 if e>0 else yi,f)
      t0^=t
    return t0
  A=[[ev(Mx[i][j])^(1 if i==j else 0) for j in range(r)] for i in range(r)]
  u=nullvec(A,f);w=solve(A,u,f)
  if w is None: return "no Jordan chain (u not in image)"
  q=r//2;conj=lambda a:fpow(a,1<<(d//2),f)
  # h(w,u) = conj(w)^T J u
  hv=0
  for i in range(q): hv^=pmulm(conj(w[i]),u[q+i],f)^pmulm(conj(w[q+i]),u[i],f)
  return f"c = h(w,u) {'!= 0' if hv else '= 0'}"
# coupled
S0=[[frozenset({0}) if (i,j)==(0,0) else frozenset() for j in range(4)] for i in range(4)];Cc=matmulL(M1,S0)
Mc=[[M1[i][j] for j in range(4)]+[Cc[i][j] for j in range(4)] for i in range(4)]+[[frozenset()]*4+[Minv_star[i][j] for j in range(4)] for i in range(4)]
f16=[16,13,12,10,8,6,4,3,0]
print("coupled (f16):",secular(Mc,f16,8))
print("base s7 D20#1 (f16 simple):",secular(M1,f16,4))
print("s7 D16#1 (y^2+y+1)^3 ring:",secular(circs[2],[2,1,0],4))
print("s7 D20#2 (y^2+y+1)^6 (y+1 ring only):",secular(circs[5],[2,1,0],4))
random.seed(23);c23=[circuit(D) for D in (12,16,16,20)]
print("s23 D16#2 (y^2+y+1)^2 ring P=3:",secular(c23[2],[2,1,0],4))
print("s7 D12#2 simple y^2+y+1 (no ring):",secular(circs[1],[2,1,0],4))
