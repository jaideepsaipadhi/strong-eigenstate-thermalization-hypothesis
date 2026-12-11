exec(open('irr.py').read().split("found=[]")[0])
import random, math
from sympy import factorint
random.seed(5)
for trial in range(200):
    layers=[(stim.Tableau.random(2),i%2) for i in range(4)]
    M=Mpoly(layers)
    n=29
    f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    fs,ms=g.characteristic_poly().factors()
    if sorted(p.degree for p in fs)==[1,3]:
        q0=2**(d//2); out=[]
        for p in fs:
            kk=p.degree; N=2**(d*kk)-1; x=galois.Poly([1,0],field=K)
            for pr in factorint(N):
                while N%pr==0 and pow(x,N//pr,p)==galois.Poly([1],field=K): N//=pr
            out.append((kk,N, (q0**kk+1)%N==0))
        print("trial",trial,"n=29 pieces (Kdeg, order, divides q0^k+1):",out, "q0+1=",q0+1,"q0^3+1 =",q0**3+1)
        import pickle; pickle.dump([(l[0].to_numpy() if hasattr(l[0],'to_numpy') else str(l[0]),l[1]) for l in layers],open('c13.pkl','wb'))
        break
