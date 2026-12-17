import random,galois
exec(open('/tmp/l3.py').read().split("random.seed(7)")[0])
GF=galois.GF(2)
A={0,2,8};b={1,-2};tau=A^b
Sx={e for e in A}^{-1}  # S = A(y) + y^{-1}
def ap(S,M=80):
    S={e+M for e in S}
    if not S: return galois.Poly([0],field=GF)
    m=max(S);return galois.Poly([1 if (m-i) in S else 0 for i in range(m+1)],field=GF)
T=ap(tau,2)
y80inv=None
def red(S): # Laurent set -> canonical poly mod T  (y invertible mod T)
    p=ap(S,80)%T
    # multiply by y^-80 mod T
    yinv=pow(galois.Poly([1,0],field=GF),2**T.degree-2,T) if False else None
    return p
# use canonical: compare p1*y^? equal; since both shifted by same 80, comparison of red values is consistent
Lam=lambda S:{e//2 for e in S if e%2==0}
def T0(f,g): return (Lam(f), Lam(f^lp(tau,g)))
def T1(f,g): return (Lam(lp(tau,f)^g), Lam(g))
def E(f):
    r=set()
    for n in f:
        if n==0: continue
        for j in range(1,v2(n)+1): r^={n-2**j}
    return r
def Phi(f,g): return {e-1 for e in g}^E(f)
def rho(h):
    he=Lam(h);ho={(e-1)//2 for e in h if e%2}
    return he^lp(Sx,ho)
random.seed(1);ok={0:0,1:0};tot=0
for _ in range(200):
    f={random.randint(-8,8) for _ in range(5)};f=f^{-e for e in f}  # symmetric like c1, c1[0]=0
    f.discard(0)
    g={random.randint(-8,8) for _ in range(6)}
    P=Phi(f,g);tot+=1
    for d,Td in ((0,T0),(1,T1)):
        f2,g2=Td(f,g)
        lhs=red(Phi(f2,g2));rhs=red(rho(P))
        # compare up to Frobenius power alternatives
        ok[d]+= (lhs==rhs)
print("Phi∘T_d == rho∘Phi :",ok,"of",tot)
G=galois.GF(2**T.degree,irreducible_poly=T)
def tog(p): 
    c=p.coeffs.tolist(); v=0
    for x in c: v=v*2+int(x)
    return G(v)
for d,Td in ((0,T0),(1,T1)):
    rat=set()
    for _ in range(60):
        f={random.randint(-8,8) for _ in range(5)};f=f^{-e for e in f};f.discard(0)
        g={random.randint(-8,8) for _ in range(6)}
        P=Phi(f,g);f2,g2=Td(f,g)
        l=tog(red(Phi(f2,g2)));r=tog(red(rho(P)))
        if r!=0 and l!=0: rat.add(int(l/r))
        # also test l vs r^2, r^(1/2)
    print("d",d,"distinct ratios",len(rat))
