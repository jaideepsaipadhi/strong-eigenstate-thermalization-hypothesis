# Rigorous norm-majorant for P1: right-edge coefficients of beta^{-k}(P), P Pauli on the last L sites.
# |M|_{QP} = || tr_edge(Q beta^{-k}(P))/2^L ||_op ; if the non-identity block has spectral radius < 1 then P1 holds at this h.
import numpy as np, sys, itertools
exec(open('loc.py').read().split("M=4\nUm=U(M)")[0])
def binv(A,M,Um):  # beta^{-1} = T^{-1} tau
    B=Um.conj().T@A@Um; d=2**M; B=B.reshape([2]*(2*M)); perm=list(range(1,M))+[0]
    return B.transpose(perm+[p+M for p in perm]).reshape(d,d)
Pl={'I':I,'X':X,'Y':Y,'Z':Z}
def kr(ops):
    r=np.eye(1)
    for o in ops: r=np.kron(r,o)
    return r
LS=(1,);KS=(1,2,3,4)
for hv in [float(a) for a in sys.argv[3:]]:
    h=hv; out=[]
    for L in LS:
        for k in KS:
            M=2*k+L+1; Um=U(M); left=2*k
            strs=[s for s in itertools.product('IXYZ',repeat=L) if any(c!='I' for c in s)]
            # P placed on sites [left, left+L), buffer site at end
            mats={}
            for s in strs:
                A=kr([I]*left+[Pl[c] for c in s]+[I]); 
                for _ in range(k): A=binv(A,M,Um)
                mats[s]=A
            n=len(strs); Mj=np.zeros((n,n))
            dl=2**left; de=2**L
            for j,s in enumerate(strs):
                A=mats[s].reshape(dl,de,2,dl,de,2)
                # buffer site must be identity (support check)
                for i,q in enumerate(strs):
                    Q=kr([Pl[c] for c in q]).conj().T
                    co=np.einsum('aebcfd,fe->abcd',A,Q)/de  # trace over edge with Q
                    co=np.trace(co,axis1=1,axis2=3)/2  # buffer: trace (should be identity)
                    Mj[i,j]=np.linalg.norm(co,2)
            rho=max(abs(np.linalg.eigvals(Mj)))
            out.append(f'L={L},k={k}: rho={rho:.3f}')
    print(f'h={hv}',' | '.join(out),flush=True)
