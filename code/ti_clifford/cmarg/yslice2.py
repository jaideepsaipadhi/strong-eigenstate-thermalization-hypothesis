exec(open('pumpL.py').read().split("for Aexp in")[0])
for Aexp in ([0,2,8],[0,2,8,14],[0,2,10],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); nu=max(n0,n1,8)
    a0=GF([1 if i==2 else 0 for i in range(n)])
    hits=[]
    for l in range(0,6):
        r=nu
        while (r+l)%p: r+=1
        for v in itertools.product((0,1),repeat=l):
            f=rf(lam,T0,T1,list(v)+[1]*r+[1-x for x in v])[n:]
            if np.array_equal(f,a0): hits.append(''.join(map(str,v)))
    print(Aexp,"u with spacer readout on Y(h) = a0(h):",hits[:12])
