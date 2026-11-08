# Momentum-resolved joint solve for Lemma A'. Unknowns: w_{k,q} on (S_top(k))_q, k=3..floor(L/2), per momentum q.
import numpy as np, sys, scipy.linalg as sla
from generation import layer, hop, dw, pi_op
from gen_top import down
from induct2 import flip
from induct3 import c1_op
def rot(L,k):
    S,idx=layer(L,k); n=len(S); C=np.zeros((n,n))
    for a,s in enumerate(S): C[idx[tuple(sorted((x+1)%L for x in s))],a]=1
    return C
def qbasis(C,L,q,B=None):          # orthonormal basis of eigenspace C v = e^{2 pi i q/L} v inside span(B)
    lam=np.exp(2j*np.pi*q/L); n=C.shape[0]
    P=sum((lam**(-m))*np.linalg.matrix_power(C,m) for m in range(L))/L
    if B is not None: P=P@B@B.conj().T
    u,s,_=np.linalg.svd(P); return u[:,s>0.5]
def run(L):
    ks=list(range(3,L//2+1)); allk=range(0,L+1)
    C={k:rot(L,k) for k in allk}
    Stop={k:(lambda D:(lambda u,s,vh: vh[(s>1e-9).sum():].T)(*np.linalg.svd(D)))(down(L,k)) for k in ks}
    upm={j:down(L,j).T for j in range(1,L+1)}
    total=0
    for q in range(L):
        V={k:qbasis(C[k],L,q) for k in allk}                              # momentum-q basis of M_k
        T={k:qbasis(C[k],L,q,Stop[k]) for k in ks}                        # momentum-q basis of S_top(k)
        d={k:T[k].shape[1] for k in ks}; off={}; o=0
        for k in ks: off[k]=o; o+=d[k]**2
        if o==0: continue
        n={k:V[k].shape[1] for k in allk}
        G=np.zeros((o,o),complex)
        def Wmap(k):
            if 3<=k<=L//2:
                K=np.zeros((n[k]**2,o),complex)
                for i in ks:
                    if i>k: break
                    E=T[i]
                    for j in range(i+1,k+1): E=upm[j]@E
                    Eq=V[k].conj().T@E; Ep=np.linalg.pinv(Eq)
                    K[:,off[i]:off[i]+d[i]**2]=np.kron(Eq,Ep.T)
                return K
            kk=L-k
            if k<=2 or kk<=2: return None
            F=V[kk].conj().T@flip(L,k)@V[k]                              # M_k(q) -> M_kk(q)
            return np.kron(F.conj().T,F.T)@Wmap(kk)                          # W_k = F^dag W_kk F
        def add(R):
            nonlocal G; G+=R.conj().T@R
        for k in ks:
            K=Wmap(k); I=np.eye(n[k])
            for A in (hop(L,k),dw(L,k)):
                Aq=V[k].conj().T@A@V[k]; add((np.kron(Aq,I)-np.kron(I,Aq.T))@K)
        for a in allk:
            for b,Bf in ((a+2,pi_op),(a+1,c1_op)):
                if b>L: continue
                Ka,Kb=Wmap(a),Wmap(b)
                if Ka is None and Kb is None: continue
                Bq=V[b].conj().T@Bf(L,b)@V[a]; na,nb=n[a],n[b]
                R=np.zeros((nb*na,o),complex)
                if Kb is not None: R+=np.kron(np.eye(nb),Bq.T)@Kb
                if Ka is not None: R-=np.kron(Bq,np.eye(na))@Ka
                add(R)
        w=np.linalg.eigvalsh(G); fr=int((w<1e-9*max(w.max(),1e-30)).sum()); total+=fr
    return total
if __name__=='__main__':
    for L in [int(a) for a in sys.argv[1:]]:
        print(f"L={L}: momentum-resolved joint free dims = {run(L)}",flush=True)
