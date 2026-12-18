exec(open('pumpL.py').read().split("for Aexp in")[0])
for Aexp in ([0,2,8],[0,2,8,14]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); nu=max(n0,n1,8)
    rows=[]
    for l in range(0,8):
        r=nu
        while (r+l)%p: r+=1
        for v in itertools.product((0,1),repeat=l):
            rows.append(rf(lam,T0,T1,list(v)+[1]*r+[1-x for x in v]))
    R=GF(np.array(rows)); RY=R[:,n:]   # restrict to Y(h)=(0,h)
    a0=np.zeros(n,dtype=int); a0[2]=1  # index of y^0 (lo=-2)
    rk=np.linalg.matrix_rank(RY); rk2=np.linalg.matrix_rank(GF(np.vstack([RY,GF(a0)])))
    print(Aexp,"spacer span on Y-slice",rk,"of",n,"| a0 in span:",rk==rk2)
