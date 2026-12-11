import stim,galois,numpy as np,math
from sympy import factorint
GF2=galois.GF(2)
def Mpoly(layers,N=40):
    T=stim.Tableau(N)
    for t,off in layers:
        for c in range(0,N,2): T.append(t,[(c+off)%N,(c+off+1)%N])
    nc=N//2; M=[[set() for _ in range(4)] for _ in range(4)]
    for j,(p,q) in enumerate([('X',0),('X',1),('Z',0),('Z',1)]):
        out=T.x_output(q) if p=='X' else T.z_output(q)
        for s in range(N):
            v=out[s]; cell,kk=divmod(s,2); e=cell if cell<nc//2 else cell-nc
            if v in(1,2): M[kk][j]^={e}
            if v in(2,3): M[2+kk][j]^={e}
    return M
found=[]
import random
for trial in range(60):
    layers=[(stim.Tableau.random(2),i%2) for i in range(4)]
    M=Mpoly(layers); res=[]
    for n in [11,13,19]:
        f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree
        K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
        ev=lambda S: sum((eta**(e%n) for e in S),K(0))
        g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
        chi=g.characteristic_poly(); fs,ms=chi.factors()
        res.append((n,[p.degree for p in fs]))
    print(res) if trial<15 else None
    if all(r[1]==[4] for r in res): found.append((trial,res,layers)); print(trial,res)
    if len(found)>=2: break
import pickle; pickle.dump([(t,r,[(str(l[0]),l[1]) for l in L]) for t,r,L in found],open('irr_found.pkl','wb'))
print("found",len(found))
