# Memory-lean momentum-resolved joint solve. Every constraint residual = sum_t  El_t w_{b_t} Er_t  (rows x cols).
import numpy as np, sys
from generation import layer, hop, dw, pi_op
from gen_top import down
from induct2 import flip
from induct3 import c1_op
from joint_q import rot, qbasis
def run(L,tol=1e-9):
    ks=list(range(3,L//2+1)); allk=range(0,L+1)
    C={k:rot(L,k) for k in allk}
    Stop={k:(lambda u,s,vh: vh[(s>1e-9).sum():].T)(*np.linalg.svd(down(L,k))) for k in ks}
    upm={j:down(L,j).T for j in range(1,L+1)}
    HOP={k:hop(L,k) for k in allk}; DW={k:dw(L,k) for k in allk}
    PI={b:pi_op(L,b) for b in range(2,L+1)}; C1={b:c1_op(L,b) for b in range(1,L+1)}
    FL={k:flip(L,k) for k in allk}
    total=0
    for q in range(L):
        V={k:qbasis(C[k],L,q) for k in allk}; n={k:V[k].shape[1] for k in allk}
        T={k:qbasis(C[k],L,q,Stop[k]) for k in ks}; d={k:T[k].shape[1] for k in ks}
        off={}; o=0
        for k in ks: off[k]=o; o+=d[k]**2
        if o==0: continue
        def terms(k):   # W_k (on M_k(q)) = sum over (block i, El, Er) of El w_i Er
            if 3<=k<=L//2:
                out=[]
                for i in ks:
                    if i>k: break
                    E=T[i]
                    for j in range(i+1,k+1): E=upm[j]@E
                    Eq=V[k].conj().T@E; out.append((i,Eq,np.linalg.pinv(Eq)))
                return out
            kk=L-k
            if k<=2 or kk<=2: return []
            F=V[kk].conj().T@FL[k]@V[k]                       # M_k(q)->M_kk(q)
            return [(i,F.conj().T@El,Er@F) for (i,El,Er) in terms(kk)]
        G=np.zeros((o,o),complex)
        def accumulate(tl):   # tl: list of (block, El(rows x d), Er(d x cols), sign)
            nonlocal G
            if not tl: return
            rows=tl[0][1].shape[0]; cols=tl[0][2].shape[1]
            for r in range(rows):
                Rr=np.zeros((cols,o),complex)
                for (i,El,Er,sg) in tl:
                    blk=sg*np.einsum('a,bc->cab',El[r],Er).reshape(cols,d[i]*d[i])   # entry (c, a*d+b)
                    Rr[:,off[i]:off[i]+d[i]**2]+=blk
                G+=Rr.conj().T@Rr
        for k in ks:
            for A in (HOP[k],DW[k]):
                Aq=V[k].conj().T@A@V[k]
                accumulate([(i,Aq@El,Er,1) for (i,El,Er) in terms(k)]+[(i,El,Er@Aq,-1) for (i,El,Er) in terms(k)])
        for a in allk:
            for b,Bd in ((a+2,PI),(a+1,C1)):
                if b>L or b not in Bd: continue
                ta,tb=terms(a),terms(b)
                if not ta and not tb: continue
                Bq=V[b].conj().T@Bd[b]@V[a]
                accumulate([(i,El,Er@Bq,1) for (i,El,Er) in tb]+[(i,Bq@El,Er,-1) for (i,El,Er) in ta])
        w=np.linalg.eigvalsh(G); total+=int((w<tol*max(w.max(),1e-30)).sum())
    return total
if __name__=='__main__':
    for L in [int(a) for a in sys.argv[1:]]:
        print(f"L={L}: joint free dims = {run(L)}",flush=True)
