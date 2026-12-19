# h=pi/4 KIM: Z0 anticommutes with T^a tau^k Z0  iff  [y^a] p_k = 1,  p_k = t p_{k-1} + p_{k-2} over F2, t = y + 1 + 1/y.
import numpy as np, sys, random
K=int(sys.argv[1]); off=K   # store coefficient of y^a at index a+K
p=[np.zeros(2*K+1,np.uint8) for _ in range(K+1)]; p[1][off]=1
t=np.zeros(3,np.uint8)+1
for k in range(2,K+1):
    p[k]=(np.convolve(p[k-1],t)[1:-1]+p[k-2])%2
# check against brute force (clifford_orbit.py): coefficient table for small k
assert p[2][off-1]==p[2][off]==p[2][off+1]==1
def anti(u,w):
    dk=abs(w[0]-u[0]); da=w[1]-u[1]
    return dk>0 and abs(da)<=K and p[dk][off+da]==1
pts=[(k,a) for k in range(K//2+1) for a in range(-k,k+1)]
best=[]
rng=random.Random(0)
for trial in range(int(sys.argv[2])):
    order=pts[:]; rng.shuffle(order)
    if trial==0: order.sort()
    C=[]
    for q in order:
        if all(anti(q,c) for c in C): C.append(q)
    if len(C)>len(best): best=C
print(f"K={K}: best clique {len(best)}: {sorted(best)}")
