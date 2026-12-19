exec(open("idembase.py").read())
exec(open("idfast.py").read())
GF2=galois.GF(2)
for Az in [[0,2,3,5,6,7,8],[0,4,5,6,8,9,10,12,13,14,16] ]:
    T0,T1,lam,n=build([2*i for i in Az])
    T0g=GF2(np.array(T0,dtype=np.int64)); E0=idpow_fast(T0,40000)
    if E0 is None: print(Az,"idpow failed"); continue
    E0=GF2(np.array(E0,dtype=np.int64))
    Fb=E0.column_space().T            # basis of F (columns)
    Z=GF2.Zeros((2*n,2)); Z[2+1,0]=1; Z[n+2+1,1]=1   # (y,0),(0,y)
    # Z∩F
    A=np.hstack([Fb,Z]); ns=A.null_space()
    ZF=[ (Z@r[Fb.shape[1]:]) for r in ns]
    print(Az,"dim F",Fb.shape[1],"dim Z∩F",len(ZF))
    # quotient fixed space: v in F with (T0-I)v in Z∩F
    ZFm=GF2(np.array(ZF).T) if ZF else GF2.Zeros((2*n,0))
    D=(T0g-GF2.Identity(2*n))@Fb
    B=np.hstack([D,ZFm]); ns2=B.null_space()
    vs=GF2(np.array([Fb@r[:Fb.shape[1]] for r in ns2]).T)
    tot=np.hstack([vs,ZFm]).column_space().shape[0] if vs.size else 0
    print("   dim Fix(F/Z∩F) =", tot-len(ZF), " (need 2)")
