import sys
exec(open('as2.py').read().split("A1=toP")[0])
A1=toP(a)+galois.Poly([1],field=GF)
K=W+1
def ev(v1,v2,inv,form_):  # returns poly whose divisibility by f <=> expression vanishes at roots
    if inv: p1=toP({K-j for j in v1});p2=toP({K-j for j in v2})
    else: p1=toP(v1);p2=toP(v2)
    return p1+A1*p2 if form_==0 else A1*p1+p2
# NOTE a(1/alpha) vs a(alpha): at a root, use a(alpha) in both (rank-1 factorization at alpha)
import itertools
data=[]
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    data.append((v,not cls(form(v))))
for f1,i1,f2,i2 in itertools.product((0,1),(0,1),(0,1),(0,1)):
    mis_fp=mis_fn=0
    for v,z in data:
        X=ev(v[0],v[1],i1,f1);Y=ev(v[0],v[1],i2,f2)
        pred=all(X%f==0 or Y%f==0 for f in fac)
        if pred and not z: mis_fp+=1
        if z and not pred: mis_fn+=1
    print(f1,i1,f2,i2,"false-zero",mis_fp,"missed-zero",mis_fn)
