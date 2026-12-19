import numpy as np, itertools, sys
sys.argv=['x']; exec(open('collab_review/scar4_check.py').read().split('for L in (6,8):')[0])
def mats(h):
    e=lambda t: np.exp(1j*t)
    uR=e(-2*h)*np.diag([e(4*h),e(-4*h),1,1])
    uL=e(-2*h)*np.array([[np.cos(2*h),1j*np.sin(2*h),0,0],[1j*np.sin(2*h),np.cos(2*h),0,0],[0,0,e(2*h),0],[0,0,0,e(6*h)]])
    s2=np.sqrt(2)
    Q=0.5*np.array([[1,-e(2*h),-1j*s2*np.sin(h)*e(3*h),s2*np.cos(h)*e(-3*h)],[-1,-e(2*h),s2*np.cos(h)*e(3*h),-1j*s2*np.sin(h)*e(-3*h)],[0,s2,1,e(-6*h)],[s2,0,e(4*h),-e(-2*h)]])
    return uL,uR,Q
def mps4(L,h):
    uL,uR,Q=mats(h); I4=np.eye(4)
    K={(a,b):0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)}
    psi=np.zeros(2**L,complex)
    for cfg in itertools.product((0,1),repeat=L):
        M=I4
        for m in range(L//2): M=M@K[(cfg[2*m],cfg[2*m+1])]
        psi[int(''.join(map(str,cfg)),2)]=np.trace(M)
    return psi/np.linalg.norm(psi)
for h in (0.37,0.7):
    uL,uR,Q=mats(h); print("unitary",[np.allclose(M.conj().T@M,np.eye(4)) for M in (uL,uR,Q)])
    for L in (6,8,10):
        p=mps4(L,h); best=max((abs(np.vdot(p,(lambda Um: Um@Um@p)(U(L,h,o)))),o) for o in ('KDF','FDK','DKF','KFD'))
        print("h",h,"L",L,"best |<psi|U^2|psi>|",best)
    L=12; p=mps4(L,h); ops=[I]*L; ops[0]=X; ops[1]=X; print("h",h,"<X0X1>",np.vdot(p,kron(ops)@p).real,"claim",np.cos(2*h)*np.cos(4*h))
for h in (0.37,0.7,1.1):
    uL,uR,Q=mats(h)
    K=[0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)]
    E=sum(np.kron(k,k.conj()) for k in K); ev=np.sort(abs(np.linalg.eigvals(E)))[::-1]
    print("h",h,"transfer |eigs| top",np.round(ev[:4],4))
