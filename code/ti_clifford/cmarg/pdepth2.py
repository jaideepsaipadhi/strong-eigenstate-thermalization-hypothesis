exec(open('pdepth.py').read().split("def run(")[0])
def run(Aexp):
    T0,T1,lam,n=build(Aexp)
    W=lambda k:[rf(lam,T0,T1,w) for m in range(k+1) for w in itertools.product((0,1),repeat=m)]
    Pm=lambda k:[rf(lam,T0,T1,list(u)+[1-x for x in u]) for m in range(k+1) for u in itertools.product((0,1),repeat=m)]
    rk=lambda X:np.linalg.matrix_rank(GF(np.array(X)))
    for k in range(1,5):
        for j in range(k,k+3):
            a=W(k);p=Pm(j)
            print(Aexp,"words<=",k,"in pumps<=",j,":",rk(p)==rk(a+p))
for A in ([0,2,8],[0,2,8,14]): run(A)
