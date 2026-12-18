exec(open("idembase.py").read())
Aexp=[0,2,8]
T0,T1,lam,n=build(Aexp); lo=-2
def show(v):
    v=np.array(v,dtype=int); f=[lo+i for i in range(n) if v[i]]; g=[lo+i for i in range(n) if v[n+i]]; return f"f{f} g{g}"
seen={}
for l in range(1,7):
    for w in itertools.product((0,1),repeat=l):
        M=GF(np.eye(2*n,dtype=int))
        for x in w: M=(T1 if x else T0)@M
        e=idpow(M)
        if np.linalg.matrix_rank(e)==1:
            cs=e.column_space()[0]; i=int(np.nonzero(np.array(cs))[0][0])
            phi=e[i] if False else None
            # e = u phi : u=col space vector, phi = row space vector
            u=cs; ph=e.row_space()[0]
            key=(show(u),show(ph))
            seen.setdefault(key,[]).append(''.join(map(str,w)))
for (u,ph),ws in list(seen.items())[:25]:
    print("u:",u,"| phi:",ph,"| words:",ws[:4])
print("distinct rank-1 idempotents:",len(seen))
