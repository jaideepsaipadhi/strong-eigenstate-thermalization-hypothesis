# Is Z0 = a X0 + b Z0Z1 + c Y0Y1 + (tau(B)-B)  modulo translation coboundaries, with B of range <= r ?
import numpy as np, itertools, sys
from scipy.linalg import expm
h=float(sys.argv[1]); rmax=int(sys.argv[2])
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])]
def kr(ms):
    M=np.array([[1]],complex)
    for m in ms: M=np.kron(M,m)
    return M
def canon(s):
    s=list(s)
    while s and s[0]==0: s.pop(0)
    while s and s[-1]==0: s.pop()
    return tuple(s)
def pauli_decomp(M,n):
    # coefficients c_s = Tr(P_s M)/2^n for all strings s
    T=M.reshape([2]*(2*n)); out={}
    for s in itertools.product(range(4),repeat=n):
        c=np.trace(kr([P[i] for i in s])@M).real/2**n
        if abs(c)>1e-10:
            cs=canon(s)
            if cs: out[cs]=out.get(cs,0)+c
            elif abs(c)>1e-10: out[()]=out.get((),0)+c
    return out
X,Y,Z=P[1],P[2],P[3]
def step(n):
    # one Floquet step U = k^{⊗n} D F on open chain of n sites
    sg=np.array([[1-2*((i>>(n-1-j))&1) for j in range(n)] for i in range(2**n)])
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,j+1] for j in range(n-1)))
    F=np.exp(-1j*h*sg.sum(1))
    return kr([expm(-1j*np.pi/4*X)]*n)@np.diag(D*F)
for r in range(1,rmax+1):
    n=r+2; U=step(n)
    strings=[s for s in itertools.product(range(4),repeat=r) if s[0]!=0]
    cols=[]; keys={}
    def vec(d):
        v={}
        for k,c in d.items():
            if k==(): continue
            if k not in keys: keys[k]=len(keys)
            v[keys[k]]=c
        return v
    for s in strings:
        O=kr([np.eye(2)]+[P[i] for i in s]+[np.eye(2)])
        tO=U.conj().T@O@U
        d=pauli_decomp(tO,n); d[canon(s)]=d.get(canon(s),0)-1
        cols.append(vec(d))
    for s in [(1,),(3,3),(2,2)]: cols.append(vec({s:1.0}))
    tgt=vec({(3,):1.0})
    A=np.zeros((len(keys),len(cols)));b=np.zeros(len(keys))
    for j,v in enumerate(cols):
        for i,c in v.items(): A[i,j]=c
    for i,c in tgt.items(): b[i]=c
    x,res,rk,_=np.linalg.lstsq(A,b,rcond=None)
    print(f"r={r}: residual {np.linalg.norm(A@x-b):.3e}  (rank {rk}, {len(cols)} unknowns)",flush=True)
    if np.linalg.norm(A@x-b)<1e-8: print("  coefficients on X,ZZ,YY:",np.round(x[-3:],6))
    inv={v:k for k,v in keys.items()}; R=A@x-b
    big=[(inv[i],R[i]) for i in np.argsort(-abs(R)) if abs(R[i])>1e-6][:12]
    print("  residual:",[("".join("IXYZ"[c] for c in k),round(v,4)) for k,v in big])
