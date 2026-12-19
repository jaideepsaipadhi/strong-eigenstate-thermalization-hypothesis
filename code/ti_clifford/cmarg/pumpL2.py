exec(open('pumpL.py').read().split("for Aexp in")[0])
for Aexp in ([0,2,8],[0,2,8,14]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); nu=max(n0,n1,6)
    rows=[]
    for l in range(0,8):
        s=nu
        while (s+l)%p: s+=1
        for y in itertools.product((0,1),repeat=l):
            w=[1]*s+list(y)+[0]*s+[1-x for x in y]
            rows.append(rf(lam,T0,T1,w))
        print(Aexp,"family 1^s y 0^s ybar, |y|<=",l,"span",np.linalg.matrix_rank(GF(np.array(rows))),"target",2*n-2,flush=True)
