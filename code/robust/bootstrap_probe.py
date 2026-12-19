# Is {Z0, T^a tau^k Z0} a tau-image of a SMALL operator?  (anticommutator bootstrap probe)
import sys, numpy as np, itertools
exec(open('pauli_evolve.py').read().split('O={((0,3),):1.0}')[0])
from scipy.linalg import expm
# inverse generators from a 5-site open-chain matrix computation
Pm=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])]
def krn(ms):
    M=np.array([[1]],complex)
    for m in ms: M=np.kron(M,m)
    return M
n=5;sg=np.array([[1-2*((i>>(n-1-j))&1) for j in range(n)] for i in range(2**n)])
Dg=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,j+1] for j in range(n-1)))
U=krn([expm(-1j*np.pi/4*Pm[1])]*n)@np.diag(Dg*np.exp(-1j*h*sg.sum(1)))
inv={}
for p in (1,2,3):
    M=U@krn([np.eye(2)]*2+[Pm[p]]+[np.eye(2)]*2)@U.conj().T
    d={}
    for s in itertools.product(range(4),repeat=n):
        cf=np.trace(krn([Pm[i] for i in s])@M)/2**n
        if abs(cf)>1e-10: d[tuple((i-2,q) for i,q in enumerate(s) if q)]=cf
    inv[p]=d
def ginv(site,p): return {tuple((s+site,q) for s,q in k):v for k,v in inv[p].items()}
def tauinv(A):
    out={}
    for k,v in A.items():
        T={():v}
        for s,p in k: T=smul(T,ginv(s,p))
        for kk,vv in T.items(): out[kk]=out.get(kk,0)+vv
    return {k:v for k,v in out.items() if abs(v)>1e-11}
def width(A):
    if not A: return 0
    ss=[s for k in A for s,_ in k]; return max(ss)-min(ss)+1
Z0={((0,3),):1.0}
O=Z0
for k in range(1,kmax+1):
    O=tau(O)
    for a in range(-k,k+1):
        Oa={tuple((s+a,p) for s,p in key):v for key,v in O.items()}
        C=smul(Z0,Oa); C2=smul(Oa,Z0)
        for kk,vv in C2.items(): C[kk]=C.get(kk,0)+vv
        C={kk:vv/2 for kk,vv in C.items() if abs(vv)>1e-11}
        if not C: continue
        ws=[width(C)]; B=C
        for j in range(k):
            B=tauinv(B); ws.append(width(B))
        j=int(np.argmin(ws))
        print(f"k={k} a={a:+d}: anticommutator width {ws[0]}, widths under tau^-j: {ws}  (min at j={j})",flush=True)
