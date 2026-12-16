import time
src=open('local.py').read().split("random.seed(23);c23")[0]
exec(src)
def m2(A,B):
  return [[frozenset(set(lmul(A[i][0],B[0][j]))^set(lmul(A[i][1],B[1][j]))) for j in range(2)] for i in range(2)]
def randsr():
  s=set()
  for _ in range(random.randint(1,3)):
    k=random.randint(0,3)
    if k==0: s^={0}
    else: s^={k,-k}
  return frozenset(s)
random.seed(9);t0=time.time();stats={};hits=[]
for trial in range(5000):
  M=[[frozenset({0}),frozenset()],[frozenset(),frozenset({0})]]
  for _ in range(random.randint(2,6)):
    p=randsr()
    E=[[frozenset({0}),p],[frozenset(),frozenset({0})]] if random.random()<.5 else [[frozenset({0}),frozenset()],[p,frozenset({0})]]
    M=m2(M,E)
  tau=set(M[0][0])^set(M[1][1])
  if not tau: continue
  lo=min(tau);fp=sp.Poly(sum(Y**(e-lo) for e in tau),Y,modulus=2)
  for h,mult in sp.factor_list(fp.as_expr(),modulus=2)[1]:
    hp=sp.Poly(h,Y,modulus=2);d=hp.degree();co_=[int(c)%2 for c in hp.all_coeffs()]
    if d<2 or co_!=co_[::-1]: continue
    fe=[d-i for i,c in enumerate(co_) if c]
    try: _,ds,nt=analyse_f(M,fe,r=2)
    except Exception: continue
    key=(d,min(mult,2));s=stats.setdefault(key,[0,0]);s[0]+=1;s[1]+=(nt>0)
    if nt>0 and d>=4: hits.append((trial,d,mult))
  if time.time()-t0>150: break
print("trials",trial+1,dict(sorted(stats.items())),"hits d>=4:",hits[:10])
