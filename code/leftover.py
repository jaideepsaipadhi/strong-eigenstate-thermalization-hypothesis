import numpy as np
from generation import layer
from induct4 import top, base_rows, fold_rows
from induct3 import c1_op
L,k=7,3; S=top(L,k); n=S.shape[0]; d=S.shape[1]; K=np.kron(S,S)
M=np.vstack(base_rows(L,k,K,n)+fold_rows(L,k,c1_op(L,k+1),K,n))
u,s,vh=np.linalg.svd(M); w=vh[-1].conj().reshape(d,d); W=S@w@S.T
# dihedral image on M_3
Sub,idx=layer(L,k)
def perm_mat(f):
    P=np.zeros((n,n))
    for a,s in enumerate(Sub): P[idx[tuple(sorted(f(x) for x in s))],a]=1
    return P
G=[perm_mat(lambda x,m=m:(x+m)%L) for m in range(L)]+[perm_mat(lambda x,m=m:(-x+m)%L) for m in range(L)]
Ptop=S@S.T
Gt=np.array([(Ptop@g@Ptop).ravel() for g in G]).T
coef,res,rk,_=np.linalg.lstsq(Gt,W.ravel(),rcond=None)
print("leftover W in span of dihedral elements on S_top:", np.linalg.norm(Gt@coef-W.ravel())/np.linalg.norm(W) < 1e-8)
Csh=G[1]; print("commutes with rotation:", np.linalg.norm(W@Csh-Csh@W) < 1e-8)
print("dihedral coefficients (rot 0..6 | refl 0..6):", np.round(coef/np.abs(coef).max(),3))
