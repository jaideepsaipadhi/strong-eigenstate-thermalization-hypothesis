import numpy as np, galois, stim
k=12; F=galois.GF(2**k); Qp=2**k; N=Qp-1; g0=F.primitive_element
rng=np.random.default_rng(1)
pw=[F(1)];
for i in range(N-1): pw.append(pw[-1]*g0)
log={int(x):i for i,x in enumerate(pw)}
trv=np.array([int(sum((F(y)**(2**i) for i in range(k)),F(0))) if y else 0 for y in range(Qp)])
ints=np.array([int(x) for x in pw])
for m in [3,5,13,63]:
    if N%m: continue
    wy,Vy=np.linalg.eig(stim.Tableau.random(2).to_unitary_matrix(endian='little'))
    worst=0;dmax=0
    for trial in range(4):
        a=int(rng.integers(1,Qp)); b=int(rng.integers(1,Qp))
        # X^a Z^b on labels: |y> -> (-1)^{Tr(b y)} |y+a>
        Fa=F(a); Fb=F(b)
        shift=np.array([int(F(y)+Fa) for y in range(Qp)])
        sgn=np.array([(-1)**trv[int(Fb*F(y))] for y in range(Qp)])
        Oy=stim.PauliString.random(2).to_unitary_matrix(endian='little')
        for jtarget in rng.integers(0,N,3):
            # eigenvalue of chi_j (on zeta=g0^m): exp(2pi i j m/N); choose lambda = that * wy[0]
            lam=np.exp(2j*np.pi*jtarget*m/N)*wy[0]
            vecs=[]
            for r in range(4):
                base=lam/wy[r]   # need chi_j(zeta)=base
                ph=np.angle(base)/(2*np.pi)*N/m
                for t in range(m):
                    j=(ph+t*N/m)
                    if abs(j-round(j))>1e-6: continue
                    j=int(round(j))%N
                    v=np.zeros(Qp,complex); v[ints]=np.exp(2j*np.pi*j*np.arange(N)/N)/np.sqrt(N)
                    vecs.append(np.kron(v,Vy[:,r]))
                if abs(base-1)<1e-9: 
                    v=np.zeros(Qp,complex); v[0]=1; vecs.append(np.kron(v,Vy[:,r]))
            B=np.array(vecs).T
            # apply O
            Bl=B.reshape(Qp,4,-1)
            OB=np.zeros_like(Bl); OB[shift]=sgn[:,None,None]*Bl
            OB=np.einsum('ab,ybk->yak',Oy,OB).reshape(Qp*4,-1)
            A=B.conj().T@OB; worst=max(worst,np.linalg.norm(A,2)); dmax=max(dmax,B.shape[1])
    print(f"Q'={Qp} index m={m}: max ||P_E O P_E|| = {worst:.4f}, d_E={dmax}, bound d_E(2sqrtQ'+2)/(Q'-1)={dmax*(2*np.sqrt(Qp)+2)/N:.3f}",flush=True)
