# Joint layer-wise solve for Lemma A': unknown W_k on S_top(k) for k=3..floor(L/2); y = g + sum W_k.
import numpy as np, sys
import scipy.sparse as sp
from generation import layer, hop, dw, pi_op
from gen_top import down
from induct2 import flip
from induct3 import c1_op
def top(L,k):
    u,s,vh=np.linalg.svd(down(L,k)); return vh[(s>1e-9).sum():].T
def run(L):
    ks=list(range(3,L//2+1)); S={k:top(L,k) for k in ks}; n={k:S[k].shape[0] for k in ks}; d={k:S[k].shape[1] for k in ks}
    off={}; o=0
    for k in ks: off[k]=o; o+=d[k]*d[k]
    G=np.zeros((o,o))
    up={j:down(L,j).T for j in range(1,L//2+1)}          # M_{j-1} -> M_j, S_L-equivariant
    def Wmap(k):   # vec of (y-g) on M_k: sum over i in ks, i<=k of E w_i E^+  (E = transported copy of S_top(i))
        if k in ks:
            K=np.zeros((n[k]*n[k],o))
            for i in ks:
                if i>k: break
                E=S[i]
                for j in range(i+1,k+1): E=up[j]@E
                Ep=np.linalg.pinv(E)
                K[:,off[i]:off[i]+d[i]**2]=np.kron(E,Ep.T)
            return K
        if k<=2: return None                                   # known: W=0
        kk=L-k                                                 # mirror layer
        if kk<=2: return None
        F=flip(L,k)                                            # M_k -> M_{kk}
        K=Wmap(kk)
        return np.asarray(sp.kron(sp.csr_matrix(F.T),sp.csr_matrix(F.T))@K)
    def add(R):
        nonlocal G; G+=R.T@R
    for k in ks:
        K=Wmap(k); nk=n[k]
        I=sp.identity(nk,format='csr')
        for A in (hop(L,k),dw(L,k)):
            A=sp.csr_matrix(A); add(np.asarray((sp.kron(A,I)-sp.kron(I,A.T))@K))
    # cross-layer: B: M_a -> M_b ; constraint W_b B = B W_a
    for a in range(0,L+1):
        for b,B in ((a+2,lambda a=a:pi_op(L,a+2)),(a+1,lambda a=a:c1_op(L,a+1))):
            if b>L: continue
            Ka,Kb=Wmap(a),Wmap(b)
            if Ka is None and Kb is None: continue
            Bm=B(); na,nb=Bm.shape[1],Bm.shape[0]
            R=np.zeros((nb*na,o))
            Bs=sp.csr_matrix(Bm)
            if Kb is not None: R+=np.asarray(sp.kron(sp.identity(nb),Bs.T)@Kb)
            if Ka is not None: R-=np.asarray(sp.kron(Bs,sp.identity(na))@Ka)
            add(R)
    w=np.linalg.eigvalsh(G); free=int((w<1e-9*w.max()).sum())
    # dihedral leftovers: elements of C[D_L] commuting with rotation, zero on S0+S1+S2, counted on tops k=3..L/2
    def act(k,f):
        Sub,idx=layer(L,k); P=np.zeros((len(Sub),len(Sub)))
        for a,s in enumerate(Sub): P[idx[tuple(sorted(f(x) for x in s))],a]=1
        return P
    els=[lambda x,m=m:(x+m)%L for m in range(L)]+[lambda x,m=m:(-x+m)%L for m in range(L)]
    low=[0,1,2]; vecs=[]
    for f in els:
        v=[]
        for k in low+ks:
            Pt=(top(L,k) if k>=1 else np.ones((1,1))) 
            if k==0: v.append(np.ones(1)); continue
            T=top(L,k); v.append((T.T@act(k,f)@T).ravel())
        vecs.append(np.concatenate(v))
    V=np.array(vecs).T
    rot=[act(k,els[1]) for k in low[1:]+ks]
    # space of coefficient vectors c with: zero on low blocks, commuting with rotation on all blocks
    lowlen=1+sum(top(L,k).shape[1]**2 for k in (1,2))
    rows=[V[:lowlen]]
    for k,Rk in zip(low[1:]+ks,rot):
        T=top(L,k); Rt=T.T@Rk@T; dk=T.shape[1]
        rows.append(np.array([ (lambda Z: (Z@Rt-Rt@Z).ravel())((T.T@act(k,f)@T)) for f in els]).T)
    M=np.vstack(rows); sv=np.linalg.svd(M,compute_uv=False)
    null_c=V.shape[1]-(sv>1e-9*sv[0]).sum()
    # dimension of resulting operators on tops (some coefficient vectors may act as zero)
    uu,ss,vv=np.linalg.svd(M); C=vv[(ss>1e-9*ss[0]).sum():].T
    ops=V[lowlen:]@C; ddih=np.linalg.matrix_rank(ops,tol=1e-8) if ops.size else 0
    print(f"L={L}: joint free dims = {free};  dihedral leftovers (commute w/ rotation, zero on S0-S2) = {ddih}",flush=True)
for L in [int(a) for a in sys.argv[1:]]: run(L)
