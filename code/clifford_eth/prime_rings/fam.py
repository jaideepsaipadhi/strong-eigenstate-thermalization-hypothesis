import pickle,stim,galois,numpy as np,math
d0=pickle.load(open('c13.pkl','rb'))
layers=[]
for tup,off in d0:
    layers.append((stim.Tableau.from_numpy(**dict(zip(['x2x','x2z','z2x','z2z','x_signs','z_signs'],tup))) if len(tup)==6 else stim.Tableau.from_numpy(*tup),off))
exec(open('irr.py').read().split("found=[]")[0].split("GF2=galois.GF(2)")[1].join(["GF2=galois.GF(2)",""]) if False else "")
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
M=Mpoly(layers)
def smallmult(p,K,N):
    x=galois.Poly([1,0],field=K); one=galois.Poly([1],field=K)
    if pow(x,N,p)!=one: return None
    m=1
    for r in [3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,33,35,37,41,43,45,47,49,51,53,55,57,59,61,63,65,67,71,73,75,77,79,81,83,85,89,91,93,95,97,99,101,103,105,107,109,113,127,129,131,137,139,141,145,149,151,153,155,157,163,165]:
        if N%r==0 and pow(x,N//r,p)==one: m=max(m,r)
    return m
for n in [29,37,53,59,61,67,83]:
    f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1]
    if len(f)!=1: print(n,"not single block"); continue
    f=f[0]; d=f.degree; q0=2**(d//2)
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    fs,ms=g.characteristic_poly().factors()
    degs=[p.degree for p in fs]
    info=[]
    for p in fs:
        kk=p.degree; info.append((kk,smallmult(p,K,q0**kk+1)))
    line=f"n={n} d={d} pattern={sorted(degs)} (deg,mult_lower)={info}"
    if sorted(degs)==[1,3]:
        p3=[p for p in fs if p.degree==3][0]; m1=[m for kk,m in info if kk==1][0]; m3=[m for kk,m in info if kk==3][0]
        R=K(np.zeros((4,4),int)); P=K(np.eye(4,dtype=int))
        for c in p3.coeffs[::-1]: R=R+c*P; P=P@g
        ker={}
        for s in [2,4,6]:
            cols=[]
            for comp in range(4):
                for e in range(s):
                    v=K([0,0,0,0]); v[comp]=eta**e; w=R@v
                    cols.append(np.concatenate([np.array(w[i].vector()) for i in range(4)]))
            ker[s]=4*s-np.linalg.matrix_rank(GF2(np.array(cols).T))
        B=2**3*m1*m3*(q0+1)*2*q0**-1.5
        line+=f" ker(local->no 3-piece) {ker}  bound={B:.3g}"
    print(line,flush=True)
