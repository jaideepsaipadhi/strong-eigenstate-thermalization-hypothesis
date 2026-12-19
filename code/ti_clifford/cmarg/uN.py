exec(open("idembase.py").read())
Aexp=[0,2,8]; T0,T1,lam,n=build(Aexp); lo=-2
def show(v):
    v=np.array(v,dtype=int); return "f"+str([lo+i for i in range(n) if v[i]])+" g"+str([lo+i for i in range(n) if v[n+i]])
for N in range(1,22):
    M=T1@np.linalg.matrix_power(T0,N)
    e=idpow(M); r=np.linalg.matrix_rank(e)
    if r==1:
        u=e.column_space()[0]; ph=e.row_space()[0]
        print(N,"rank1 u:",show(u),"| phi:",show(ph),"| lam(u)=",int((lam@u)))
    else: print(N,"rank",r)
