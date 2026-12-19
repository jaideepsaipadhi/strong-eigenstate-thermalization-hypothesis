exec(open('/tmp/lamphi.py').read().split("import itertools")[0])
K2=20;D=2*(2*K2+1)
def full(f,g):
    v=np.zeros(D,dtype=np.uint8)
    for e in f: v[e+K2]=1
    for e in g: v[2*K2+1+e+K2]=1
    return v
def unfull(v): return ({i-K2 for i in range(2*K2+1) if v[i]},{i-K2 for i in range(2*K2+1) if v[2*K2+1+i]})
def basis(rows):
    if len(rows)==0: return np.zeros((0,D),dtype=np.uint8)
    M=G2(np.array(rows,dtype=np.uint8)); R=M.row_reduce(); R=np.array(R,dtype=np.uint8)
    return R[R.any(axis=1)]
S=np.eye(D,dtype=np.uint8)
for it in range(60):
    new=[]
    for v in S:
        f,g=unfull(v)
        for Td in (T0,T1):
            a,b=Td(f,g); assert all(abs(e)<=K2 for e in a|b); new.append(full(a,b))
    S2=basis(new)
    if S2.shape[0]==S.shape[0] and np.linalg.matrix_rank(G2(np.vstack([S,S2])))==S.shape[0]: break
    S=S2
print("stable span dim (exact):",S.shape[0],"after",it,"iterations")
PH=np.array([rv(Phi(*unfull(v))) for v in S])
ns=G2(PH.T).null_space(); Kv=basis((np.array(ns,dtype=np.uint8)@S)%2)
print("dim ker Phi in stable span:",Kv.shape[0],"| Phi rank:",np.linalg.matrix_rank(G2(PH)))
def inspan(v,B): return np.linalg.matrix_rank(G2(np.vstack([B,v])))==B.shape[0]
for name,Td in (("T0",T0),("T1",T1)):
    out=sum(1 for v in Kv if not inspan(full(*Td(*unfull(v))),Kv))
    print(name,": basis vectors of kerPhi mapped outside kerPhi:",out,"of",Kv.shape[0])
# delta
d=rv(Phi(*T0({0},set())));print("delta = Phi(T0(f=1)) =",''.join(map(str,d)),"(y^-1 rep:",''.join(map(str,rv({-1}))),")")
Gf=galois.GF(2**T.degree,irreducible_poly=T)
def tog(v):
    x=0
    for i in reversed(range(len(v))): x=x*2+int(v[i])
    return Gf(x)
yinv80=Gf(2)**(-80)
def trace(a):
    s=Gf(0);x=a
    for _ in range(T.degree): s+=x;x=x**2
    return int(s)
print("Tr(delta) =",trace(tog(d)*yinv80))
# solve Psi on stable span: Psi(T_d s) = Rm Psi(s) for both d. Coordinates: express T_d s in basis S.
n=T.degree;m=S.shape[0]
SG=G2(S)
def coords(v):
    # solve c @ S = v
    A=G2(np.vstack([S,v]).T) ; 
    sol=np.linalg.solve(G2(S[:, :][:, :].T[:m,:]),G2(v[:m])) if False else None
    return None
# simpler: unknown Psi as n x D matrix acting on full vectors, restricted constraints on S basis vectors and their images
nu=n*D;rows=[]
for v in S:
    for Td in (T0,T1):
        w=full(*Td(*unfull(v)))
        for r in range(n):
            row=np.zeros(nu,dtype=np.uint8)
            row[r*D:(r+1)*D]^=w
            for s_ in range(n):
                if Rm[r,s_]: row[s_*D:(s_+1)*D]^=v
            rows.append(row)
M=G2(np.array(rows));ns=M.null_space()
# solutions restricted to S: rank of Psi values on S
dims=[]
sols=np.array(ns,dtype=np.uint8)
vals=[]
for sol in sols[:200]:
    P=sol.reshape(n,D)
    vals.append(((P@S.T)%2).flatten())
print("equivariant Psi (both T0,T1): solution space restricted to stable span has dim",np.linalg.matrix_rank(G2(np.array(vals))) if vals else 0)
# try Psi∘T0 = rho Psi, Psi∘T1 = rho (c*Psi) for constants c
def mulmat(c):
    Mc=np.zeros((n,n),dtype=np.uint8)
    for i in range(n):
        e=Gf(1<<i)*c; x=int(e)
        for j in range(n): Mc[j,i]=(x>>j)&1
    return Mc
found=[]
base=[]
for v in S:
    w0=full(*T0(*unfull(v)))
    for r in range(n):
        row=np.zeros(nu,dtype=np.uint8);row[r*D:(r+1)*D]^=w0
        for s_ in range(n):
            if Rm[r,s_]: row[s_*D:(s_+1)*D]^=v
        base.append(row)
for cint in range(1,2**n):
    Mc=(Rm@mulmat(Gf(cint)))%2
    rows=list(base)
    for v in S:
        w1=full(*T1(*unfull(v)))
        for r in range(n):
            row=np.zeros(nu,dtype=np.uint8);row[r*D:(r+1)*D]^=w1
            for s_ in range(n):
                if Mc[r,s_]: row[s_*D:(s_+1)*D]^=v
            rows.append(row)
    ns=G2(np.array(rows)).null_space()
    if ns.shape[0]:
        vals=[((np.array(sol,dtype=np.uint8).reshape(n,D)@S.T)%2).flatten() for sol in ns[:50]]
        r=np.linalg.matrix_rank(G2(np.array(vals)))
        if r>0: found.append((cint,r))
print("constants c with nonzero equivariant Psi:",found[:10],"count",len(found))
