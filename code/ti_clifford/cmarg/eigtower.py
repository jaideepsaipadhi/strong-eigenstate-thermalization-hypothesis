import sys,galois,math
from sympy import factorint
sys.argv=['x'];exec(open('b0.py').read().split("for f,e in")[0])
M=loadM('/tmp/l101z.txt');GF2=galois.GF(2)
for p,j in [(3,2),(3,3),(3,4),(5,2),(5,3)]:
    L=p**j;e=p**(j-1);n=(p-1)*e
    coeffs=[0]*(n+1)
    for i in range(p): coeffs[i*e]=1
    irr=galois.Poly(coeffs[::-1],field=GF2)
    if not irr.is_irreducible(): print(L,"Phi not irreducible");continue
    F=galois.GF(2**n,irreducible_poly=irr,verify=False);q=2**n;y=F(2)
    def ev(pp):
        x,s=pp;val=F(0);i=0
        while x:
            if x&1: val+= y**((i-s)%L)
            x>>=1;i+=1
        return val
    A=F([[ev(M[a][b]) for b in range(4)] for a in range(4)])
    fs,ms=A.characteristic_poly().factors();out=[]
    for f in fs:
        d=f.degree;N=q**d-1;fa=factorint(N);o=N
        X=galois.Poly([1,0],field=F);one=galois.Poly([1],field=F)
        for pr,k in fa.items():
            for _ in range(k):
                if pow(X,o//pr,f)==one: o//=pr
                else: break
        tor = (2**(n*d//2)+1) if (n*d)%2==0 else None
        out.append((d,o,"=q^d-1" if o==N else ("=torus" if tor and o==tor else f"idx {N//o}"),round(math.log2(o)/(n*d),3)))
    print("L",L,"deg",n,out,flush=True)
