exec(open('/tmp/cl/kern.py').read().split("K,Dc=kernel(MM)")[0])
import collections
def chi_parts(MM):
  chi=det_lam2(MM)   # dict lambda^k -> Laurent poly in y
  phi=collections.defaultdict(int)  # y^e -> poly in lambda (bitmask)
  for k,c in chi.items():
    for e in c: phi[e]^=(1<<k)
  return [v for v in phi.values() if v]
def pgcd(a,b):
  while b:
    while a and a.bit_length()>=b.bit_length(): a^=b<<(a.bit_length()-b.bit_length())
    a,b=b,a
  return a
def content(MM):
  g=0
  for v in chi_parts(MM): g=pgcd(g,v) if g else v
  return g
print('VaVb: gcd over y-coefficients of chi (as F2[lambda] poly, bitmask) =',bin(content(MM)),'-> constant roots:',content(MM).bit_length()>1)
cnt=collections.Counter()
for t in range(200):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  g=content(M2);k,_=threshold(Mo)
  cnt[('const roots' if g.bit_length()>1 else 'no const roots', k)]+=1
print(sorted(cnt.items(),key=str))
