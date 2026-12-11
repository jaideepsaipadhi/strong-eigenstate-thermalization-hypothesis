import numpy as np,galois
exec(open('phase.py').read().split("k=5;")[0])
GF2=galois.GF(2)
for k in [6]:
    Q,F,z,U,ps,coords=build(k)
    Uj=[np.eye(Q,dtype=complex)]
    for j in range(Q+1): Uj.append(Uj[-1]@U)
    trUj=[np.trace(Uj[j]) for j in range(Q+1)]
    D=2*k
    trF=lambda x:int(sum((x**(2**i) for i in range(D)),F(0)))
    for v in [F(1),F(3),F(5),F(11)]:
        P=ps(coords(v)).to_unitary_matrix(endian='little')
        tau=[np.trace(Uj[j]@P)/trUj[j] for j in range(1,Q+1)]  # c=z^j, j=1..Q
        r=[tau[j]/tau[0] for j in range(Q)]
        assert all(abs(abs(x.imag))<1e-6 or abs(x.real)<1e-6 for x in r)
        # check +-1 only
        h=[0 if (x.real>0.5) else 1 for x in r]
        ok=all(abs(abs(x.real)-1)<1e-6 for x in r)
        for E in range(1,2):
            exps=[e for e in range(-E,E+1) if e!=0]
            # unknowns: for each e, beta_e in F_{Q^2} as D bits; Tr(beta c^e) linear in bits; plus const
            rows=[];rhs=[]
            for j in range(Q):
                c=z**(j+1); row=[]
                for e in exps:
                    ce=c**e if e>0 else (c**-1)**(-e)
                    row+= [trF(F(2)**b*ce) for b in range(D)]
                row.append(1); rows.append(row); rhs.append(h[j]^h[0]*0+h[j])
            A=GF2(np.array(rows)); b=GF2(np.array(rhs))
            Ab=np.hstack([A,b.reshape(-1,1)])
            solv=np.linalg.matrix_rank(A)==np.linalg.matrix_rank(Ab)
            if solv: print(f"Q={Q} v={int(v)} pm1={ok}: h = Tr(sum_{{0<|e|<={E}}} beta_e c^e)+const  SOLVABLE"); break
        else: print(f"Q={Q} v={int(v)} pm1={ok}: no fit up to |e|<=5")
