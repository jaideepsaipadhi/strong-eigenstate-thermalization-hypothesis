# SDP outer bound on translation-invariant, tau_h-invariant states of the self-dual kicked Ising QCA.
# Variable: (n+2)-site marginal rho. Constraints: TI consistency, and one-step invariance of the n-site middle marginal.
# Output: max over the relaxation of <O>; thermal (tracial) value is 0. If max -> 0 as n grows, invariant states are certified near-thermal for O.
import numpy as np, cvxpy as cp, sys
I=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1])
def kr(*a):
    r=np.eye(1)
    for x in a: r=np.kron(r,x)
    return r
def W(m,h):
    d=2**m; b=(np.arange(d)[:,None]>>(m-1-np.arange(m)))&1; s=1-2*b
    ph=np.pi/4*sum(s[:,j]*s[:,j+1] for j in range(m-1))+h*s[:,1:m-1].sum(1)
    k=np.cos(np.pi/4)*I-1j*np.sin(np.pi/4)*X
    return kr(I,*[k]*(m-2),I)@np.diag(np.exp(-1j*ph))
def run(n,h,O):
    m=n+2; d=2**m; R=cp.Variable((d,d),hermitian=True); Wm=W(m,h)
    pt=lambda E,ax,dims: cp.partial_trace(E,dims,ax)
    mid=lambda E: pt(pt(E,0,[2]*m),m-2,[2]*(m-1))
    c=[R>>0,cp.trace(R)==1,pt(R,0,[2]*m)==pt(R,m-1,[2]*m),mid(Wm@R@Wm.conj().T)==mid(R)]
    Ob=kr(I,O,*[I]*(m-1-O.shape[0].bit_length()+1)) if False else None
    Ob=np.kron(np.kron(I,O),np.eye(2**(m-1-int(np.log2(O.shape[0])))))
    p=cp.Problem(cp.Maximize(cp.real(cp.trace(Ob@R))),c); p.solve(solver='SCS',eps=1e-6,max_iters=20000)
    return p.value
ZZ=np.kron(Z,Z)
if __name__=='__main__':
    import argparse,warnings; warnings.filterwarnings('ignore')
    ap=argparse.ArgumentParser(); ap.add_argument('n',type=int,nargs='+'); ap.add_argument('--h',type=float,default=0.3)
    ap.add_argument('--obs',default='ZZ',choices=['ZZ','Z','X']); a=ap.parse_args()
    O={'ZZ':ZZ,'Z':Z,'X':X}[a.obs]
    for n in a.n: print(f"h={a.h} n={n} max<{a.obs}>={run(n,a.h,O):.4f}",flush=True)
