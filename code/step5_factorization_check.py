# At h=0 (where solutions of (star) exist) check the forced structure derived for any solution A:
#   A' = M^dag A M = exp(i b S2) (X_1 (x) Xi) exp(-i b S2),  S2 = Z_1 X_2 Z_3,  Xi on [2,n] with X/Y at site 2 on every string.
import numpy as np,itertools
from scipy.linalg import expm
P=[np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1]).astype(complex)]
X,Y,Z=P[1],P[2],P[3]
def kron(ops):
    O=np.array([[1.]],complex)
    for o in ops:O=np.kron(O,o)
    return O
def solve(n,b,h):
    L=n+4;Dm=2**L;idx=np.arange(Dm);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1));M=expm(-1j*b*X)@expm(-1j*h*Z);e=np.cos(2*h)*Y+np.sin(2*h)*X
    strs=list(itertools.product(range(4),repeat=n));Mn=kron([M]*n);Ns=[];Ts=[]
    for q in strs:
        A=kron([P[a] for a in q]);Ap=Mn.conj().T@A@Mn
        O=np.kron(np.kron(np.kron(Z,Ap),e),np.eye(4));Ns.append((np.conj(d)[:,None]*O*d[None,:]).reshape(-1))
        Ts.append(kron([P[0],Y]+[P[a] for a in q]+[Z,P[0]]).reshape(-1))
    C=-(np.array(Ts).conj()@np.array(Ns).T)/Dm;w,V=np.linalg.eig(C);return strs,M,Mn,w,V
for n,b in ((3,0.6),(4,0.6)):
    strs,M,Mn,w,V=solve(n,b,0.0);sel=np.where(abs(abs(w)-1)<1e-9)[0];print('n=%d b=%.1f h=0: %d unimodular eigenvalues'%(n,b,len(sel)))
    rng=np.random.default_rng(0);coef=V[:,sel]@(rng.normal(size=len(sel))+1j*rng.normal(size=len(sel)))   # generic solution in the span (per eigenvalue would be cleaner; test each)
    ok=[]
    for k in sel:
        A=sum(V[i,k]*kron([P[a] for a in s]) for i,s in enumerate(strs));Ap=Mn.conj().T@A@Mn
        S2=kron([Z,X,Z]+[P[0]]*(n-3));R=expm(-1j*b*S2)@Ap@expm(1j*b*S2)
        # site-1 content of R: project onto X_1 (x) anything
        T=R.reshape([2]*(2*n));T=np.moveaxis(T,[0,n],[0,1]).reshape(4,-1)       # site-1 (row,col) index first
        comps={nm:np.linalg.norm(np.tensordot(Pm.conj().reshape(-1),T,axes=(0,0)))/2 for nm,Pm in zip('IXYZ',P)}
        tot=np.sqrt(sum(v**2 for v in comps.values()));ok.append(comps['X']/tot)
    print('   fraction of each solution\'s rotated A\' carried by X at site 1 (should be 1):',np.round(ok,6))
