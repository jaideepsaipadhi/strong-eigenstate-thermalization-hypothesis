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
    R=GF(np.array(rows))
    M=GF(np.eye(2*n,dtype=int))
    for _ in range(3*p+nu): M=T0@M
    Im=M.column_space().T  # columns basis
    print(Aexp,"dim Im T0^inf",Im.shape[1],"spacer rank on Im",np.linalg.matrix_rank(R@Im),"(full-1 =",Im.shape[1]-1,")")
    # kernel part: nullspace of T0^m
    Kr=M.null_space().T
    print("   dim ker T0^inf",Kr.shape[1],"spacer rank on ker",np.linalg.matrix_rank(R@Kr))
