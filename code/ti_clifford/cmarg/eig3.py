import sys,galois,numpy as np
from sympy import factorint
sys.argv=['x'];exec(open('b0.py').read().split("for f,e in")[0])
M=loadM(sys.argv_lay if False else '/tmp/l101z.txt')
for L in [int(a) for a in sys.stdin.read().split()]:
    irr=galois.Poly([1]*L,field=galois.GF(2))
    if not irr.is_irreducible(): print(L,"skip");continue
    F=galois.GF(2**(L-1),irreducible_poly=irr,verify=False);q=2**(L-1);y=F(2)
    def ev(p):
        x,s=p;val=F(0);i=0
        while x:
            if x&1: val+= y**((i-s)%L)
            x>>=1;i+=1
        return val
    A=F([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    cp=A.characteristic_poly();fs,ms=cp.factors()
    out=[]
    for f in fs:
        d=f.degree;N=q**d-1;fa=factorint(N);o=N
        X=galois.Poly([1,0],field=F);one=galois.Poly([1],field=F)
        for p_,k in fa.items():
            for _ in range(k):
                if pow(X,o//p_,f)==one: o//=p_
                else: break
        out.append((d,o,N//o,round(float(o).__float__() and __import__("math").log2(o)/((L-1)*d),3)))
    print("L",L,"[deg, order, index, log_Q order]:",out,flush=True)
