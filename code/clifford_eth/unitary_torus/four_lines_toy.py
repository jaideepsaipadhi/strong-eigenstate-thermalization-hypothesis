import numpy as np, itertools, sys
exec(open('phase.py').read().split("k=5;")[0])
rng=np.random.default_rng(0)
for k in [2,3,4]:
    Q,F,z,U,ps,coords=build(k)
    w,V=np.linalg.eig(U); V,_=np.linalg.qr(V)
    o=Q+1; base=np.angle(w)  # piece eigenphases (each piece uses U^{e_i})
    exps=[1,2,4,7]  # generators zeta^{e_i}: still order Q+1 if gcd(e,Q+1)=1
    exps=[e for e in exps if np.gcd(e,o)==1][:4]
    while len(exps)<4: exps.append(1)
    ph=[np.round(np.mod(e*base,2*np.pi),8) for e in exps]
    worst=0; dEmax=0
    for trial in range(3):
        Ps=[]
        for i in range(4):
            bits=rng.integers(0,2,2*k); bits[0]=1
            P=ps(bits).to_unitary_matrix(endian='little'); Ps.append(V.conj().T@P@V)  # piece matrix in eigenbasis (same for all powers)
        tot=np.mod(ph[0][:,None,None,None]+ph[1][None,:,None,None]+ph[2][None,None,:,None]+ph[3][None,None,None,:],2*np.pi)
        tot=np.round(tot,6).ravel()
        vals=np.unique(tot)
        for val in rng.choice(vals,min(6,len(vals)),replace=False):
            idx=np.where(np.isclose(tot,val))[0]; dEmax=max(dEmax,len(idx))
            I=np.array(np.unravel_index(idx,(Q,)*4))
            A=np.ones((len(idx),len(idx)),complex)
            for i in range(4): A*=Ps[i][np.ix_(I[i],I[i])]
            worst=max(worst,np.linalg.norm(A,2))
    print(f"q0=Q={Q}: d_E~{dEmax}, max ||P_E O P_E|| = {worst:.4f}, q0^-1/2={Q**-0.5:.3f}",flush=True)
