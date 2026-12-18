exec(open("idembase.py").read())
Aexp=[10,16]
T0,T1,lam,n=build(Aexp)
(n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
while R<max(n0,n1,8): R+=p
E0=GF(np.eye(2*n,dtype=int))
for _ in range(R): E0=T0@E0
Fb=E0.column_space().T
# all-word observability on F
F=[lam];fr=[lam]
while fr:
    nf=[]
    for f in fr:
        for T in (T0,T1):
            g=f@T
            if np.linalg.matrix_rank(GF(np.array(F+[g])))>len(F): F.append(g);nf.append(g)
    fr=nf
print("all-word rank on V",len(F),"of",2*n,"| on F",np.linalg.matrix_rank(GF(np.array(F))@Fb),"dimF",Fb.shape[1])
rows=[lam]
for l in range(1,8):
    for w in itertools.product((0,1),repeat=l):
        M=GF(np.eye(2*n,dtype=int))
        for x in w: M=(T1 if x else T0)@M
        rows.append(lam@idpow(M))
print("all idempotents |w|<=7 rank on F",np.linalg.matrix_rank(GF(np.array(rows))@Fb))
print("T0+T1 rank",np.linalg.matrix_rank(T0+T1),"of",2*n)
