import numpy as np, itertools, sys
exec(open('collab_review/d4_check.py').read().split('for h in (0.37,0.7):')[0])
def mpsK(L,K,shift):
    D=K[(0,0)].shape[0]; psi=np.zeros(2**L,complex)
    for cfg in itertools.product((0,1),repeat=L):
        c=cfg[shift:]+cfg[:shift] if shift else cfg  # dimer (1,2),(3,4)...,(L-1,0)
        M=np.eye(D)
        for m in range(L//2): M=M@K[(c[2*m],c[2*m+1])]
        psi[int(''.join(map(str,cfg)),2)]=np.trace(M)
    return psi
h=0.53; L=8
uL,uR,Q=mats(h)
K0={(a,b):0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)}
M1=np.array([[np.exp(-1j*h),-1j*np.exp(1j*h)],[-1j*np.exp(-1j*h),np.exp(1j*h)]])/np.sqrt(2)
N={}
for c in (0,1):
  for d in (0,1):
    N[(c,d)]=-1j*sum(M1[c,b]*M1[d,a]*(1j)**(b^a)*(-1)**(b+a)*Q@np.linalg.matrix_power(uR,b)@np.linalg.matrix_power(uL,a) for b in (0,1) for a in (0,1))
K1={k:0.5*v for k,v in N.items()}
p0=mpsK(L,K0,0); p1=mpsK(L,K1,1)
v=U(L,h,'KFD')@p0
print("Prop1 overlap",abs(np.vdot(p1,v))/np.linalg.norm(p1)/np.linalg.norm(v))
print("M1 = k F ?", np.allclose(M1, expm(-1j*np.pi/4*X)@expm(-1j*h*Z)))
