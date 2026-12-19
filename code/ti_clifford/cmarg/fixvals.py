exec(open("idembase.py").read())
exec(open("idfast.py").read())
lo=-2
for Az in ([0,2,3,5,6,7,8],[0,4,5,6,7,9,10,11,12,13,14,15,16]):
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp); I=GF(np.eye(2*n,dtype=int))
    e0=GF(idpow_fast(T0,5000)%2); Fb=e0.column_space().T
    nsp=((T0+I)@Fb).null_space(); Fix=Fb@nsp.T
    def show(v):
        v=np.array(v,dtype=int); return "f"+str([lo+i for i in range(n) if v[i]])+" g"+str([lo+i for i in range(n) if v[n+i]])
    print("A(z)",Az)
    for j in range(Fix.shape[1]): print("  fix",j,show(Fix[:,j]))
    vals=[]
    for N in range(0,24):
        Mx=T1@np.linalg.matrix_power(T0,N) if N else T1
        e=idpow_fast(Mx,6000); r=(np.array(lam,dtype=np.int64)@e%2)
        vals.append(tuple(int(x) for x in (GF(r)@Fix)))
    print("  lam e_N on fix basis, N=0..23:",vals)
