exec(open("idembase.py").read())
exec(open("idfast.py").read())
import sys
for Az in ([0,2,3,5,6,7,8],[0,4,5,6,7,9,10,11,12,13,14,15,16]):
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    I=GF(np.eye(2*n,dtype=int))
    E0=GF(np.array(np.linalg.matrix_power(np.array(T0,dtype=np.int64),1)%2))
    # F = image of T0^R; get via idempotent
    e0=GF(idpow_fast(T0,5000)%2); Fb=e0.column_space().T
    # T0 restricted order on F: check unipotent
    M=np.array(T0,dtype=np.int64); P=np.eye(2*n,dtype=np.int64); o=None
    for t in range(1,300):
        P=(M@P)%2
        if np.array_equal((P@np.array(Fb,dtype=np.int64))%2,np.array(Fb,dtype=np.int64)): o=t;break
    # fixed space in F
    K_=(T0+I)@Fb; nsp=K_.null_space()   # coefficient vectors c with (T0-I)Fb c=0
    Fix=(Fb@nsp.T) if nsp.shape[0] else None
    z=GF(np.zeros((2*n,1),dtype=int)); z[n+3,0]=1
    dimFix=Fix.shape[1]; inter=dimFix+1-np.linalg.matrix_rank(GF(np.hstack([np.array(Fix),np.array(z)])))
    rows=[lam]
    for N in range(0,40):
        w=[1]+[0]*N; Mx=GF(np.eye(2*n,dtype=int))
        for x in w: Mx=(T1 if x else T0)@Mx
        e=idpow_fast(Mx,6000)
        if e is not None: rows.append(GF(np.array(lam,dtype=np.int64)@e%2))
    r=np.linalg.matrix_rank(GF(np.array(rows))@Fix)
    print(Az,"order of T0 on F:",o,"(2-power?)","dim Fix",dimFix,"Z∩Fix",inter,"rank of {lam e_N} on Fix",r,"target",dimFix-inter,flush=True)
