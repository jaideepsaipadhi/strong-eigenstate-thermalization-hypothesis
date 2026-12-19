# matrix-valued Delsarte bound with operator types {Z0, X0} at generic h, exact-zero pattern from multi_S.py (assumed for k<=R)
import numpy as np, cvxpy as cp, sys
R=int(sys.argv[1]); G=int(sys.argv[2])
# allowed (alpha,beta,k,a) with k>=0 ; types 0=Z,1=X
allow=[]
allow.append((0,1,0,0))  # Z0,X0 anticommute (gives also (1,0,0,0) by symmetry)
for k in range(1,R+1):
    for s in (1,-1):
        allow+= [(0,0,k,s*(k-1)),(0,1,k,s*(k-1)),(1,0,k,s*k),(1,1,k,s*k)]
allow=list(dict.fromkeys(allow))
x=cp.Variable(len(allow)); dZ=cp.Variable(); dX=cp.Variable()
th=np.linspace(0,2*np.pi,G,endpoint=False)
cons=[dZ+dX==1]
obj=dZ
for i,(al,be,k,a) in enumerate(allow):
    if (al,be,k,a)==(0,0,0,0): continue
    if al==0 and be==0: obj=obj+2*x[i]   # Phi_ZZ(d)+Phi_ZZ(-d)
for t1 in th:
    for t2 in th:
        M=[[dZ+0j,0j],[0j,dX+0j]]
        terms=[[0,0],[0,0]]
        for i,(al,be,k,a) in enumerate(allow):
            ph=np.exp(1j*(k*t1+a*t2))
            terms[al][be]=terms[al][be]+x[i]*ph
            terms[be][al]=terms[be][al]+x[i]*np.conj(ph)   # Phi(-d) = Phi(d)^T
        H=cp.bmat([[dZ+terms[0][0],terms[0][1]],[terms[1][0],dX+terms[1][1]]])
        cons.append(cp.bmat([[cp.real(H),-cp.imag(H)],[cp.imag(H),cp.real(H)]])>>0)
pr=cp.Problem(cp.Maximize(obj),cons); pr.solve(solver='SCS',eps=1e-6)
print(f"R={R}: max Phi_hat_ZZ(0) = {pr.value:.4f}  => |omega(Z0)| <= {1/np.sqrt(pr.value):.4f}")
