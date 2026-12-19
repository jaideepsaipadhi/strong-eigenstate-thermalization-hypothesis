exec(open('/tmp/phisolve.py').read().split("# unknowns")[0])
random.seed(3);ok=0;tot=0
for _ in range(100):
    f={random.randint(-10,10) for _ in range(6)};g={random.randint(-10,10) for _ in range(6)}
    for _ in range(30): f,g=random.choice((T0,T1))(f,g)
    a=rv(Phi(*T1(f,g)));b=(Rm@rv(Phi(f,g))%2).astype(np.uint8)
    tot+=1;ok+=np.array_equal(a,b)
print("T1-equivariance on stabilised states:",ok,"/",tot)
defs=[]
for _ in range(200):
    f={random.randint(-10,10) for _ in range(6)};g={random.randint(-10,10) for _ in range(6)}
    for _ in range(30): f,g=random.choice((T0,T1))(f,g)
    d=rv(Phi(*T1(f,g)))^(Rm@rv(Phi(f,g))%2).astype(np.uint8)
    defs.append(d)
D=galois.GF(2)(np.array(defs))
print("rank of T1 defects on stable states:",np.linalg.matrix_rank(D))
