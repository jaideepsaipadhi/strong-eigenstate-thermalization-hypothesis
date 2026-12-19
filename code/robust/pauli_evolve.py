# Heisenberg evolution of Pauli sums under self-dual KIM (any h) using tau on generators.
import numpy as np, sys
h=float(sys.argv[1]); kmax=int(sys.argv[2])
c2,s2=np.cos(2*h),np.sin(2*h)
# single-qubit products: P_a P_b = ph * P_c   (0=I,1=X,2=Y,3=Z)
mul={}
for a in range(4):
    for b in range(4):
        M={0:np.eye(2),1:np.array([[0,1],[1,0]]),2:np.array([[0,-1j],[1j,0]]),3:np.diag([1,-1])}
        R=M[a]@M[b]
        for cc in range(4):
            ph=np.trace(M[cc].conj().T@R)/2
            if abs(ph)>1e-12: mul[(a,b)]=(cc,ph)
def smul(A,B):  # A,B: dict {tuple of (site,pauli) sorted: coeff}
    out={}
    for ka,va in A.items():
        da=dict(ka)
        for kb,vb in B.items():
            d=dict(da); ph=va*vb
            for s,p in kb:
                q=d.get(s,0); r,f=mul[(q,p)]; ph*=f
                if r: d[s]=r
                else: d.pop(s,None)
            key=tuple(sorted(d.items()))
            out[key]=out.get(key,0)+ph
    return {k:v for k,v in out.items() if abs(v)>1e-13}
def gen(site,p):  # tau of single-site Pauli
    if p==2: return {((site,3),):-1.0}
    if p==1: return {((site-1,3),(site,1),(site+1,3)):-c2, ((site-1,3),(site,2),(site+1,3)):s2}
    if p==3: return {((site-1,3),(site,2),(site+1,3)):-c2, ((site-1,3),(site,1),(site+1,3)):-s2}
def tau(A):
    out={}
    for k,v in A.items():
        T={():v}
        for s,p in k: T=smul(T,gen(s,p))
        for kk,vv in T.items(): out[kk]=out.get(kk,0)+vv
    return {k:v for k,v in out.items() if abs(v)>1e-13}
O={((0,3),):1.0}
for k in range(1,kmax+1):
    O=tau(O)
    # shifts a such that T^a O anticommutes with Z0: every term has X or Y at site -a
    sites=range(-k,k+1)
    anti=[]
    for a in range(-k,k+1):
        s=-a
        if all(dict(key).get(s,0) in (1,2) for key in O): anti.append(a)
    print(f"k={k}: {len(O)} strings; exactly anticommuting shifts a={anti}",flush=True)
