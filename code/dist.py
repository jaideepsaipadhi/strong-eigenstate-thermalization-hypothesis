# dist(x, C_N) for x = single-site Pauli at site 0, window K=2+2N. tests P1 directly.
import numpy as np, sys, itertools
exec(open('comm.py').read().split("print('dims'")[0])
def iter_(ops,f,n):
    for _ in range(n): ops=[f(o,K,UK) for o in ops]
    return ops
for P,name in ((X,'X0'),(Z,'Z0')):
    x=ombig(P,0,K)
    # basis of C_N: products of basis elements of C_n, n<N
    Cs=[iter_(C0,beta,n) for n in range(N)]
    B=[np.eye(2**K)]
    for Cn in Cs: B=[b@c for b in B for c in Cn]
    V=np.array([b.ravel() for b in B]).T
    Q,_=np.linalg.qr(V)
    proj=(Q@(Q.conj().T@x.ravel())).reshape(x.shape)
    print(f'h={sys.argv[1]} N={N} x={name}: dim C_N basis {len(B)}, ||x - E(x)||_op = {np.linalg.norm(x-proj,2):.3f}, HS frac {np.linalg.norm(x-proj)/np.linalg.norm(x):.3f}')
