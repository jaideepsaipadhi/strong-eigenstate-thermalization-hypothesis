import numpy as np
exec(open('/tmp/th/rec.py').read().split("kap=0.65")[0])
print('a(4^m - 1), m=1..10:',[int(a[4**m-1]) for m in range(1,11)])
# search: does pattern a(c*(4^m-1)) hold? general: times t_j = c*4^j; lag c*4^i(4^(j-i)-1) -> a(c*(4^k-1)) by a(4n)=a(n)
for c in range(1,40):
  vals=[int(a[c*(4**k-1)]) for k in range(1,10) if c*(4**k-1)<len(a)]
  if all(vals): print('c=',c,': {c*4^j} pairwise anticommuting, all k checked:',len(vals))
