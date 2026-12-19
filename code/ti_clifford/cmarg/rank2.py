exec(open('/tmp/ker2.py').read().split("# try Psi∘T0")[0].split("# solve Psi on stable span")[0])
n=T.degree;import itertools
def mulmat(c):
    Mc=np.zeros((n,n),dtype=np.uint8)
    for i in range(n):
        x=int(Gf(1<<i)*c)
        for j in range(n): Mc[j,i]=(x>>j)&1
    return Mc
nu=2*n*D
imgs0=[(v,full(*T0(*unfull(v)))) for v in S]; imgs1=[(v,full(*T1(*unfull(v)))) for v in S]
def solve(M):  # M: 2x2 list of Gf elements
    rows=[]
    for comp in range(2):
        off=comp*n*D
        for v,w in imgs0:
            for r in range(n):
                row=np.zeros(nu,dtype=np.uint8);row[off+r*D:off+(r+1)*D]^=w
                for s_ in range(n):
                    if Rm[r,s_]: row[off+s_*D:off+(s_+1)*D]^=v
                rows.append(row)
    B=[[ (Rm@mulmat(M[i][j]))%2 for j in range(2)] for i in range(2)]
    for i in range(2):
        for v,w in imgs1:
            for r in range(n):
                row=np.zeros(nu,dtype=np.uint8);row[i*n*D+r*D:i*n*D+(r+1)*D]^=w
                for j in range(2):
                    for s_ in range(n):
                        if B[i][j][r,s_]: row[j*n*D+s_*D:j*n*D+(s_+1)*D]^=v
                rows.append(row)
    ns=G2(np.array(rows)).null_space()
    if ns.shape[0]==0: return 0
    vals=[((np.array(sol,dtype=np.uint8).reshape(2*n,D)@S.T)%2).flatten() for sol in ns[:80]]
    return np.linalg.matrix_rank(G2(np.array(vals)))
z,o=Gf(0),Gf(1)
res=[]
for a,b,c,d in itertools.product((0,1),repeat=4):
    M=[[Gf(a),Gf(b)],[Gf(c),Gf(d)]]
    r=solve(M)
    if r: res.append(((a,b,c,d),r))
print("F2-entry matrices M with nonzero rank-2 equivariant Psi:",res)
