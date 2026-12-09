# Clifford fidelity F_q(h) = max_P |c_P|^2 for tau_h^q(Z_0) = sum c_P P (Pauli expansion), open chain big enough
import numpy as np, sys
def U(M,h):
    d=2**M; idx=np.arange(d); b=(idx[:,None]>>(M-1-np.arange(M)))&1; z=1-2*b
    ph=np.pi/4*(z[:,:-1]*z[:,1:]).sum(1)+h*z.sum(1)
    k=(np.eye(2)-1j*np.array([[0,1],[1,0]]))/np.sqrt(2); K=np.eye(1)
    for _ in range(M): K=np.kron(K,k)
    return K@np.diag(np.exp(-1j*ph))
def pauli_coeffs(O,M):
    # c_P = tr(P O)/2^M ; transform by contracting each site with Pauli basis
    T=O.reshape([2]*(2*M))
    P=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
    for j in range(M):
        T=np.tensordot(P,T,axes=([1,2],[M-j+j*0 if False else None,None])) if False else T
    # simple route: vectorize via einsum per site
    T=O.reshape([2]*(2*M))
    for j in range(M):
        # contract row index j and col index j with P^T: c = sum_{ab} P_{ba} T_{..a..b..}
        T=np.tensordot(T,P,axes=([0,M-j],[2,1]))  # moves new index to end
    return T.reshape(-1)
for q in range(1,5):
    M=2*q+3; Z0=np.kron(np.kron(np.eye(2**(q+1)),np.diag([1.,-1])),np.eye(2**(q+1)))
    row=[]
    for h in np.linspace(0,np.pi/2,17):
        Um=U(M,h); O=Z0
        for _ in range(q): O=Um.conj().T@O@Um
        c=pauli_coeffs(O,M); row.append(np.max(np.abs(c))**2)
    print(f'q={q} F_q(h), h=0..pi/2 step pi/32:',' '.join(f'{v:.2f}' for v in row),flush=True)
