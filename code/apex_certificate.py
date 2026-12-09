import numpy as np,itertools
from scipy.optimize import minimize
from scipy.linalg import expm
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1])
P=[I,X,Y,Z]
def kr(L):
    r=np.array([[1.]])
    for a in L:r=np.kron(r,a)
    return r
n=6
def site(o,j):return kr([o if k==j else I for k in range(n)])
def U(h):
    HZ=sum(np.pi/4*site(Z,j)@site(Z,j+1) for j in range(n-1))+h*sum(site(Z,j) for j in range(n))
    HX=sum(np.pi/4*site(X,j) for j in range(n))
    return expm(-1j*HX)@expm(-1j*HZ)
def ops(sites):
    out=[]
    for s in itertools.product(range(4),repeat=len(sites)):
        if any(s):
            L=[I]*n
            for k,j in enumerate(sites):L[j]=P[s[k]]
            out.append(kr(L))
    return out
def run(h):
    u=U(h);tau=lambda A:u.conj().T@A@u
    # check tau convention: tau(Y)=-Z
    s=1 if np.allclose(tau(site(Y,2)),-site(Z,2)) else -1
    tg=tau if s==1 else (lambda A:u@A@u.conj().T)
    base=TARGET
    Aops=ops([2,3,4]);Gops=ops([1,2,3,4])
    gens=[A-tg(A) for A in Aops]+[G-np.roll(np.roll(G.reshape([2]*2*n),1,0),0,0).reshape(2**n,2**n)*0 for G in []]
    # gauge: G on (1,2,3) minus shift to (2,3,4)
    def sh(G):
        Gt=G.reshape([2]*(2*n));Gt=np.moveaxis(Gt,list(range(n))+list(range(n,2*n)),[ (k+1)%n for k in range(n)]+[n+(k+1)%n for k in range(n)]);return Gt.reshape(2**n,2**n)
    gens+=[G-sh(G) for G in Gops]
    # restrict to sites 0..4 support ok; compute lam max on full 6-site (upper bound of block norm)
    def f(x):
        M=base+sum(xi*g for xi,g in zip(x,gens));M=(M+M.conj().T)/2
        w,V=np.linalg.eigh(M);v=V[:,-1]
        return w[-1],np.array([np.real(v.conj()@g@v) for g in gens])
    x=np.zeros(len(gens));best=None
    for beta in [5,20,80]:
        def fs(x):
            M=base+sum(xi*g for xi,g in zip(x,gens));M=(M+M.conj().T)/2
            w,V=np.linalg.eigh(M);e=np.exp(beta*(w-w[-1]));p=e/e.sum()
            val=w[-1]+np.log(e.sum())/beta
            G=np.array([np.real(np.sum(p*np.einsum('ij,jk,ki->i',V.conj().T,g,V))) for g in gens])
            return val,G
        x=minimize(fs,x,jac=True,method='L-BFGS-B',options={'maxiter':300}).x
    return f(x)[0]

import sys
PP={'X':X,'Y':Y,'Z':Z,'I':I}
for name in sys.argv[2:]:
    for sg in (1,-1):
        TARGET=sg*kr([PP[name[k-2]] if 2<=k<=4 else I for k in range(n)])
        print(name,sg,round(run(float(sys.argv[1])),4),flush=True)
