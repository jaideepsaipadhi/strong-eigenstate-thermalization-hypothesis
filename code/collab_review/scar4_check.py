import numpy as np, itertools
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2)
def kron(ops):
    M=np.array([[1]],complex)
    for o in ops: M=np.kron(M,o)
    return M
def U(L,h,order):
    n=2**L; idx=np.arange(n); bits=(idx[:,None]>>(L-1-np.arange(L)))&1; sg=1-2*bits
    D=np.diag(np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))))
    K=kron([expm(-1j*np.pi/4*X)]*L); F=kron([expm(-1j*h*Z)]*L)
    return {'KDF':K@D@F,'FDK':F@D@K,'DKF':D@K@F,'KFD':K@F@D}[order]
def mps(L,h):
    Ks={(a,b):0.5*(1j)**(a^b)*expm(-2j*h*a*Z)@Hd@expm(2j*h*b*Z) for a in (0,1) for b in (0,1)}
    psi=np.zeros(2**L,complex)
    for cfg in itertools.product((0,1),repeat=L):
        M=np.eye(2)
        for m in range(L//2): M=M@Ks[(cfg[2*m],cfg[2*m+1])]
        psi[int(''.join(map(str,cfg)),2)]=np.trace(M)
    return psi/np.linalg.norm(psi)
for L in (6,8):
  for h in (0.37,1.1):
    p=mps(L,h)
    for o in ('KDF','FDK','DKF','KFD'):
        Um=U(L,h,o); v=Um@Um@p; ov=abs(np.vdot(p,v))
        if ov>1-1e-9: print("phi2: L",L,"h",h,"order",o,"|<psi|U^2|psi>|",ov, "eig", np.round(np.vdot(p,v),6))
    # antipodal singlet
    M=L//2; s=np.zeros(2**L,complex)
    for cfg in itertools.product((0,1),repeat=L):
        if all(cfg[j]!=cfg[j+M] for j in range(M)):
            s[int(''.join(map(str,cfg)),2)]=np.prod([1 if cfg[j]==0 else -1 for j in range(M)])
    s/=np.linalg.norm(s)
    for o in ('KDF','FDK'):
        print("singlet L",L,"h",h,o,abs(np.vdot(s,U(L,h,o)@s)))
print("--- index dims and X0X3")
for L in (4,6,8,10):
    h=0.37; Um=U(L,h,'KDF'); w=np.linalg.eigvals(Um@Um); lam=(-1j)**L
    print("L",L,"dim ker(U^2-(-i)^L)",int((abs(w-lam)<1e-8).sum()))
for L in (8,10,12):
    h=0.37; p=mps(L,h)
    O=kron([X,I,I,X]+[I]*(L-4)); print("L",L,"<X0X3> phi2",np.vdot(p,O@p).real," -1/4 sin^4 2h =",-0.25*np.sin(2*h)**4)
print("--- averaged")
for L in (10,12):
    h=0.7; p=mps(L,h); q=U(L,h,'KDF')@p
    vals=[]
    for st in (p,q):
        for j in (0,1):
            ops=[I]*L; ops[j]=X; ops[j+3]=X; O=kron(ops); vals.append(np.vdot(st,O@st).real)
    print("L",L,"omega2(X0X3) avg",np.mean(vals),"claim",-0.25*np.sin(2*h)**4)
