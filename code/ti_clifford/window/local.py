import sys,itertools;sys.argv=["x"]
exec(open("jordan.py").read().split('print("seed 7")')[0])
import numpy as np
from lin import gf2rank, nullspace
def lmul(a,b):
  r=set()
  for x in a:
    for y in b: r^={x+y}
  return frozenset(r)
def lmatmul(A,B):
  n=len(A)
  return [[frozenset(__import__('functools').reduce(lambda u,v:u^set(v),[lmul(A[i][k],B[k][j]) for k in range(n)],set())) for j in range(n)] for i in range(n)]
def lderiv(S): return frozenset(e-1 for e in S if e%2)
def analyse_f(Mx,fexps,r=4):
  f=0
  for e in fexps: f|=1<<e
  d=f.bit_length()-1;q=r//2
  yi=pinv(2,f)
  def ev(S,pt):  # evaluate Laurent poly at pt (field elem)
    ip=pinv(pt,f);t0=0
    for e in S:
      t=1
      for _ in range(abs(e)): t=pmulm(t,pt if e>0 else ip,f)
      t0^=t
    return t0
  fp=lambda a,k: __import__('functools').reduce(lambda u,_:pmulm(u,u,f),range(k),a)
  zeta=2  # y mod f is a root
  eta=fp(zeta,d-1)  # zeta^(1/2) = zeta^(2^(d-1))
  iota=lambda a: fp(a,d//2)
  sqrtf=lambda a: fp(a,d-1)
  # matrices at eta: M^n for n<r and M^{2i}, (M^{2i})' for i<r
  I=[[frozenset({0}) if i==j else frozenset() for j in range(r)] for i in range(r)]
  pw=[I]
  for k in range(2*r): pw.append(lmatmul(pw[-1],Mx))
  Mn=[[[ev(pw[n][i][j],eta) for j in range(r)] for i in range(r)] for n in range(r)]
  M2=[[[ev(pw[2*i][a][b],eta) for b in range(r)] for a in range(r)] for i in range(r)]
  M2d=[[[ev(lderiv(pw[2*i][a][b]),eta) for b in range(r)] for a in range(r)] for i in range(r)]
  Jm=[[1 if (abs(a-b)==q) else 0 for b in range(r)] for a in range(r)]
  def tr(a): 
    t=0;x=a
    for _ in range(d): t^=x;x=pmulm(x,x,f)
    return t&1
  def herm(x,K,y):  # iota(x)^T K y
    s=0
    for a in range(r):
      ia=iota(x[a])
      if not ia: continue
      for b in range(r):
        if K[a][b] and y[b]: s^=pmulm(ia,pmulm(K[a][b],y[b],f),f)
    return s
  def JK(K): return [[ __import__('functools').reduce(lambda u,v:u^v,[pmulm(Jm[a][c],K[c][b],f) for c in range(r)],0) for b in range(r)] for a in range(r)]
  JMn=[JK(K) for K in Mn];JM2=[JK(K) for K in M2];JM2d=[JK(K) for K in M2d]
  # x basis over F2: e_a * 2^k
  xb=[]
  for a in range(r):
    for k in range(d):
      v=[0]*r;v[a]=1<<k;xb.append(v)
  xs=xb+[[u^w for u,w in zip(xb[i],xb[j])] for i in range(len(xb)) for j in range(i+1,len(xb))]
  # unknown gamma: r*d bits
  nG=r*d
  def gam(bits): return [ (bits>>(n*d))&((1<<d)-1) for n in range(r)]
  def cond_vec(bits):
    g=gam(bits);out=[]
    # (*) : sum_i g_i M2_i + iota(g_i) M2_i^{-1} = 0 ; use M^{-2i}: compute via ev of pw? use inverse = J^T iota(M)^T J ... use eval of M(eta)^{-2i} = evaluate pw at eta^{-1}? M(y)^{-1} != M(1/y). compute numerically: ι(N)^T J N = J => N^{-1} = J ι(N)^T J
    for i in range(r):
      pass
    S=[[0]*r for _ in range(r)]
    for i in range(r):
      N=M2[i];Ninv=[[ __import__('functools').reduce(lambda u,v:u^v,[pmulm(Jm[a][c],__import__('functools').reduce(lambda u2,v2:u2^v2,[pmulm(iota(N[e][c]),Jm[e][b],f) for e in range(r)],0),f) for c in range(r)],0) for b in range(r)] for a in range(r)]
      for a in range(r):
        for b in range(r):
          S[a][b]^=pmulm(g[i],N[a][b],f)^pmulm(iota(g[i]),Ninv[a][b],f)
    for a in range(r):
      for b in range(r):
        for k in range(d): out.append((S[a][b]>>k)&1)
    # (2): for all x: sum_i Tr(g_i [herm(x,JM2_i,x) + eta*herm(x,JM2d_i,x)]) - sum_n Tr(sqrt(g_n) herm(x,JMn_n,x)) = 0
    for x in xs:
      val=0
      for i in range(r):
        val^=tr(pmulm(g[i],herm(x,JM2[i],x)^pmulm(eta,herm(x,JM2d[i],x),f),f))
        val^=tr(pmulm(sqrtf(g[i]),herm(x,JMn[i],x),f))
      out.append(val)
    return out
  def triv_vec(bits):
    g=gam(bits);out=[]
    for x in xs:
      val=0
      for n in range(r): val^=tr(pmulm(sqrtf(g[n]),herm(x,JMn[n],x),f))
      out.append(val)
    return out
  C=np.array([cond_vec(1<<b) for b in range(nG)],dtype=np.uint8)  # rows = basis images
  T=np.array([triv_vec(1<<b) for b in range(nG)],dtype=np.uint8)
  # solution space = {c : c@C = 0} ; trivial = {c: c@T=0}
  sol=nullspace(C.T.copy()) if C.any() else np.eye(nG,dtype=np.uint8)
  dsol=len(sol)
  if dsol==0: return d,0,0
  # rank of trivial-form map restricted to solutions = number of nontrivial
  img=(sol.astype(int)@T.astype(int))%2
  return d,dsol,gf2rank(img.astype(np.uint8))
random.seed(23);c23=[circuit(D) for D in (12,16,16,20)]
random.seed(7);c7=[circuit(D) for D in (12,12,16,16,20,20)]
random.seed(101);c101={}
for t in range(5):
  D=random.choice((12,16,20,24));Mx=circuit(D)
  c101[t]=Mx
for name,Mx,fe in [("s23 D16#2 ord3 (ring)",c23[2],[2,1,0]),("s7 D16#1 ord3 (ring)",c7[2],[2,1,0]),("s7 D12#2 ord3 simple (no ring)",c7[1],[2,1,0]),("s101 t3 ord9 (no ring)",c101[3],[6,3,0]),("s101 t4 ord5 (no ring)",c101[4],[4,3,2,1,0])]:
  d,ds,nt=analyse_f(Mx,fe)
  print(f"{name}: d={d}; local solutions dim {ds}; nontrivial (rank on forms) {nt}",flush=True)
