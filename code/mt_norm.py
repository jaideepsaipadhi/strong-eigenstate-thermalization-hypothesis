# ||M_t|| on traceless block operators: M_t[s',s] = <s, tau_t(s')> at infinite T, self-dual KIM
import numpy as np, itertools, sys
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1])
P1=[I,X,Y,Z]
def kron(l):
    o=np.array([[1.]])
    for a in l:o=np.kron(o,a)
    return o
def U_kim(n,J,b,h):
    N=2**n;idx=np.arange(N);bits=(idx[:,None]>>(n-1-np.arange(n)))&1;z=1-2*bits
    E=J*(z[:,:-1]*z[:,1:]).sum(1)+h*z.sum(1)
    Uz=np.diag(np.exp(-1j*E))
    kx=np.cos(b)*I-1j*np.sin(b)*X
    return kron([kx]*n)@Uz
def run(l,t,h,buf=1):
    n=l+2*t+2*buf; U=U_kim(n,np.pi/4,np.pi/4,h); Ud=U.conj().T
    Ut=np.linalg.matrix_power(U,t); Utd=Ut.conj().T
    off=t+buf; strings=[s for s in itertools.product(range(4),repeat=l) if any(s)]
    ops=[kron([I]*off+[P1[k] for k in s]+[I]*(n-off-l)) for s in strings]
    M=np.zeros((len(ops),len(ops)))
    ev=[Utd@o@Ut for o in ops]
    D=2**n
    for i,a in enumerate(ops):
        for j,e in enumerate(ev):
            M[i,j]=np.real(np.trace(a@e))/D
    return np.linalg.svd(M,compute_uv=False)
if __name__=='__main__':
  h=float(sys.argv[1]) if len(sys.argv)>1 else 0.6
  for l in (1,2,3):
    for t in range(1,6):
        if l+2*t+2>11: break
        s=run(l,t,h); print(f"l={l} t={t} ||M_t||={s[0]:.4f}  2nd={s[1]:.4f}",flush=True)
