exec(open('fam2.py').read().split("nlist=")[0])
from sympy import primerange,n_order
import collections,time
cnt=collections.Counter(); rows=[]
t0=time.time()
for n in primerange(20,400):
    if n_order(2,n)!=n-1: continue
    f=galois.Poly([1]+[0]*(n-1)+[1],field=GF2)//galois.Poly([1,1],field=GF2); d=n-1
    K=galois.GF(2**d,irreducible_poly=f,verify=False); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    pat=tuple(sorted(p.degree for p in g.characteristic_poly().factors()[0]))
    cnt[pat]+=1; rows.append((n,pat))
    if time.time()-t0>250: break
print(rows); print(dict(cnt))
