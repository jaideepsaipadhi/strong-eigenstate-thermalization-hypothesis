exec(open('/tmp/cl/krylov.py').read().split('for p in ()')[0])
def kappa(p):
  v=vecp(p);cols=[v]
  for _ in range(3): cols.append((A*cols[-1]).applyfunc(sp.expand))
  Kr=sp.Matrix.hstack(*cols)
  # rank over F2(y): substitute random elements of F_2^k? use symbolic rank mod 2 via polys -> evaluate minors
  import itertools
  for k in (4,3,2,1):
    for R in itertools.combinations(range(4),k):
      for Cc in itertools.combinations(range(4),k):
        if not P2(Kr.extract(list(R),list(Cc)).det()).is_zero: return k
  return 0
for p in ('IXIYYZY','IYXIYYZ','IXXZXIX','XIYYZY','XYZXY'):
  print(p,'Krylov rank over F2(y):',kappa(p),flush=True)
