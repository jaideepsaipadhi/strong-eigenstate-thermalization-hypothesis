# Is there anything to find with no symmetry and no tuning?  Open chain, uniform but otherwise random nearest-neighbour two-site term
# (no reflection, no antiunitary-odd structure, no conservation law).  For mid-spectrum eigenstates: largest deviation of single-site
# observables at the centre from the local (energy-window) average, and the smallest half-chain entropy.
import numpy as np
P=[np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1]).astype(complex)]
def embed(op,j,N):
    O=np.array([[1.]],complex)
    for k in range(N):O=np.kron(O,op if k==j else P[0])
    return O
def run(N,kind,seed):
    rng=np.random.default_rng(seed);D=2**N;H=np.zeros((D,D),complex)
    if kind=='generic':
        h2=sum(rng.normal()*np.kron(P[a],P[b]) for a in range(4) for b in range(4) if a+b>0)
        for j in range(N-1):H+=np.kron(np.kron(np.eye(2**j),h2),np.eye(2**(N-j-2)))
    else:                                  # staggered-field Ising chain of R2.89 (control with a known rainbow state)
        c=N//2
        for j in range(N-1):H+=0.83*embed(P[3],j,N)@embed(P[3],j+1,N)
        for j in range(N):
            H+=0.61*embed(P[1],j,N)
            if (j-c)%2==1:H+=0.47*embed(P[3],j,N)
    w,V=np.linalg.eigh(H);mid=np.arange(D//4,3*D//4);c=N//2;dev=0
    for a in (1,2,3):
        O=embed(P[a],c,N);ex=np.real(np.einsum('ij,ij->j',V.conj(),O@V));sm=np.convolve(ex,np.ones(41)/41,mode='same');dev=max(dev,abs(ex-sm)[mid].max())
    S=[]
    for k in mid[::4]:
        sv=np.linalg.svd(V[:,k].reshape(2**(N//2),-1),compute_uv=False)**2;sv=sv[sv>1e-14];S.append(-(sv*np.log(sv)).sum())
    return dev,min(S),np.median(S)
for kind in ('generic','staggered Ising (control)'):
    for N in (9,11):
        r=[run(N,'generic' if kind=='generic' else 'ising',s) for s in ((1,2,3) if kind=='generic' else (0,))]
        print('%-26s N=%2d: largest single-site deviation at the centre over mid-spectrum eigenstates: %s ; min / median half-chain entropy: %s'%(kind,N,' '.join('%.3f'%x[0] for x in r),' '.join('%.2f/%.2f'%(x[1],x[2]) for x in r)),flush=True)
