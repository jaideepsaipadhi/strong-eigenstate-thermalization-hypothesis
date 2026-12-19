# eps(k,a) = ||{Z0, T^a tau^k Z0}||/2  at generic h, via Pauli dict -> matrix on the support
import numpy as np, sys
exec(open('pauli_evolve.py').read().split('O={((0,3),):1.0}')[0].replace("kmax=int(sys.argv[2])","kmax=int(sys.argv[2])"))
P1=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])]
O={((0,3),):1.0}
for k in range(1,kmax+1):
    O=tau(O)
    n=2*k+1; row=[]
    for a in range(-k,k+1):
        s=-a  # site of Z0 relative to O's frame
        Pp={key:v for key,v in O.items() if dict(key).get(s,0) in (0,3)}
        if not Pp: row.append(0.0); continue
        M=np.zeros((2**n,2**n),complex)
        for key,v in Pp.items():
            d=dict(key); m=np.array([[1]],complex)
            for site in range(-k,k+1): m=np.kron(m,P1[d.get(site,0)])
            M+=v*m
        row.append(np.abs(np.linalg.eigvalsh((M+M.conj().T)/2)).max())
    print(f"k={k}: "+" ".join(f"{x:.3f}" for x in row),flush=True)
