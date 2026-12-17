import galois
from sympy import factorint
for L in [11,13,19,29,37,53,59,61]:
    irr=galois.Poly([1]*L,field=galois.GF(2))
    F=galois.GF(2**(L-1),irreducible_poly=irr,verify=False);q=2**(L-1);y=F(2);O=F(1)
    N=q-1;fa=factorint(N)
    def order(a):
        o=N
        for p,k in fa.items():
            for _ in range(k):
                if a**(o//p)==O: o//=p
                else: break
        return o
    print(L,"ord(1+z)=",order(O+y),"q-1=",N,"sqrt(q)+1=",2**((L-1)//2)+1)
