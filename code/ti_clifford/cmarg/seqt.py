exec(open("idembase.py").read())
import random
random.seed(11)
for t in range(4):
    dA=random.randint(3,9); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    K=np.array(T1[:n,:n],dtype=np.int64); L=np.array(T1[:n,n:],dtype=np.int64)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
    while R<max(n0,n1,8): R+=p
    s=np.zeros(n,dtype=np.int64)
    for e in Az: s[e+2]^=1
    s[1]^=1
    seq=[]
    for i in range(1,R):
        v=s.copy()
        for _ in range(R-1-i): v=(L@v)%2
        for _ in range(i): v=(K@v)%2
        seq.append(int(v[2]))
    print("A(z)",Az,"R",R,"m0~",n0,"seq a0(K^i L^{R-1-i} s):",''.join(map(str,seq)),"sum",sum(seq)%2)
