# Three-leg ladder, legs t (top), m (middle), b (bottom), rungs j = 0..R-1 (periodic along the ladder), mirror symmetry t <-> b.
# H = Jl sum_{a in t,b} Z_{a,j}Z_{a,j+1}                       (outer-leg Ising coupling)
#   + rung coupling: even rungs Jz Z_m (Z_t+Z_b), odd rungs Jx X_m (X_t+X_b)
#   + outer fields: even rungs (hx X + hy Y + hz Z) on t and b ; odd rungs gx X on t and b
#   + H_mid = ARBITRARY Hamiltonian on the middle leg (here: mixed-field Ising, Jm ZZ + ax X + az Z)
# Claim: for every eigenstate phi of H_mid alone, phi (x) prod_j chi_j is an exact eigenstate (chi = singlet on even rungs, |00>-|11> on odd rungs).
import numpy as np
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
rng=np.random.default_rng(21);R=4;N=3*R
site=lambda a,j:3*(j%R)+{'t':0,'m':1,'b':2}[a]
def ap(psi,ops):
    v=psi.reshape([2]*N)
    for s,o in ops:v=np.moveaxis(np.tensordot(o,np.moveaxis(v,s,0),axes=(1,0)),0,s)
    return v.reshape(-1)
Jl,Jz,Jx,hx,hy,hz,gx,Jm,ax,az=rng.normal(size=10)
def H(psi):
    out=np.zeros_like(psi)
    for j in range(R):
        for a in 'tb':
            out+=Jl*ap(psi,[(site(a,j),Z),(site(a,j+1),Z)])
            if j%2==0:
                out+=Jz*ap(psi,[(site('m',j),Z),(site(a,j),Z)])+hx*ap(psi,[(site(a,j),X)])+hy*ap(psi,[(site(a,j),Y)])+hz*ap(psi,[(site(a,j),Z)])
            else:
                out+=Jx*ap(psi,[(site('m',j),X),(site(a,j),X)])+gx*ap(psi,[(site(a,j),X)])
        out+=Jm*ap(psi,[(site('m',j),Z),(site('m',j+1),Z)])+ax*ap(psi,[(site('m',j),X)])+az*ap(psi,[(site('m',j),Z)])
    return out
# middle chain alone
D=2**R;Hm=np.zeros((D,D),complex)
def op1(o,j):
    O=np.array([[1.]],complex)
    for k in range(R):O=np.kron(O,o if k==j else np.eye(2))
    return O
for j in range(R):Hm+=Jm*op1(Z,j)@op1(Z,(j+1)%R)+ax*op1(X,j)+az*op1(Z,j)
w,V=np.linalg.eigh(Hm)
sing=np.array([0,1,-1,0])/np.sqrt(2);phim=np.array([1,0,0,-1])/np.sqrt(2)
res=[]
for n in range(D):
    # assemble: order factors as (middle chain R sites) (rung0 t,b) (rung1 t,b) ...
    psi=V[:,n].astype(complex);order=[site('m',j) for j in range(R)]
    for j in range(R):psi=np.kron(psi,sing if j%2==0 else phim);order+=[site('t',j),site('b',j)]
    psi=np.transpose(psi.reshape([2]*N),np.argsort(order)).reshape(-1);Hp=H(psi);res.append(np.linalg.norm(Hp-w[n]*psi))
print('3-leg ladder, %d rungs (%d spins), random couplings: max residual ||H Psi_n - E_n Psi_n|| over all %d middle-chain eigenstates = %.1e'%(R,N,D,max(res)))
print('rung observables in these states: <Z_t Z_b> = -1 on even rungs, +1 on odd rungs (thermal value 0)')
