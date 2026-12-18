exec(open("idembase.py").read())
exec(open("idfast.py").read())
Aexp=eval(open('k8A.txt').read())
T0,T1,lam,n=build(Aexp)
(n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
while R<max(n0,n1,8): R+=p
print("dim W",n,"periods",p0,p1,"nu",n0,n1,flush=True)
E0=GF(np.eye(2*n,dtype=int))
for _ in range(R): E0=T0@E0
Fb=E0.column_space().T
rows=[np.array(lam,dtype=np.int64)]
for a_ in range(0,p+2):
    for b_ in range(0,p+2):
        w=[0]*a_+[1]+[0]*b_
        Mx=GF(np.eye(2*n,dtype=int))
        for x in w: Mx=(T1 if x else T0)@Mx
        e_=idpow_fast(Mx,4000)
        if e_ is not None: rows.append(np.array(lam,dtype=np.int64)@e_%2)
r=np.linalg.matrix_rank(GF(np.array(rows)%2)@Fb)
print("single-1 idempotent rank on F",r,"target",Fb.shape[1]-1,flush=True)
if r<Fb.shape[1]-1:
    for l in range(1,7):
        for w in itertools.product((0,1),repeat=l):
            Mx=GF(np.eye(2*n,dtype=int))
            for x in w: Mx=(T1 if x else T0)@Mx
            e_=idpow_fast(Mx,4000)
        if e_ is not None: rows.append(np.array(lam,dtype=np.int64)@e_%2)
        print(" +all words |w|<=",l,"rank",np.linalg.matrix_rank(GF(np.array(rows)%2)@Fb),flush=True)
