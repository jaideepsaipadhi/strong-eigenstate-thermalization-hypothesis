exec(open('pdepth.py').read().split("def run(")[0])
import sys,math
def nu_p(T):
    P=[GF(np.eye(T.shape[0],dtype=int))]
    for _ in range(300): P.append(P[-1]@T)
    for a in range(150):
        for p in range(1,150):
            if np.array_equal(P[a+p],P[a]): return a,p
for Aexp in ([0,2,8],[0,2,8,14],[0,2,10],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    assert np.array_equal(lam@T0,lam)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); nu=max(n0,n1)
    rows=[]
    for l in range(0,9):
        r=nu
        while (r+l)%p: r+=1
        for v in itertools.product((0,1),repeat=l):
            w=list(v)+[1]*r+[1-x for x in v]
            rows.append(rf(lam,T0,T1,w))
        print(Aexp,"p",p,"nu",nu,"|v0|<=",l,"span",np.linalg.matrix_rank(GF(np.array(rows))),"target",2*n-2,flush=True)
