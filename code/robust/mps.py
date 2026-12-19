import numpy as np,sys
from ring import U
from scipy.optimize import minimize
J,b,h=0.6,0.9,0.37
def mps(x,L,cell,chi):
    m=cell*2*chi*chi
    T=(x[:m]+1j*x[m:]).reshape(cell,2,chi,chi)
    psi=None
    # contract ring: amplitude = Tr(prod A^{s_j})
    st=np.eye(chi)[None,:,:]  # (configs, chi, chi)
    for j in range(L):
        A=T[j%cell]
        st=np.einsum('cab,sbd->csad',st,A).reshape(-1,chi,chi)
    amp=np.einsum('caa->c',st)
    # ordering: first site is most significant here -> consistent TI ring, ok
    return amp/np.linalg.norm(amp)
rng=np.random.default_rng(0)
if __name__=="__main__":
  for L in (10,12):
     u=U(L,J,b,h); u2=u@u
     for cell,chi,p in ((1,2,1),(2,2,2)):
         m=cell*2*chi*chi
         f=lambda x: 1-abs(np.vdot(s:=mps(x,L,cell,chi),(u if p==1 else u2)@s))
         r=min((minimize(f,rng.normal(size=2*m),method='L-BFGS-B') for _ in range(8)),key=lambda r:r.fun)
         print("L",L,"cell",cell,"chi",chi,"U^",p,f"{r.fun:.1e}",flush=True)
