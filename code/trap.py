import numpy as np
from mt_norm import U_kim, kron, I, X, Y, Z
def op_on(n, d):  # d: {site: matrix}
    return kron([d.get(i, I) for i in range(n)])
def survival(l, tau, k, h):
    tm=(k-1)*tau; n=l+1+tm+tm; off=tm          # block sites off..off+l
    U0=np.linalg.matrix_power(U_kim(n,np.pi/4,np.pi/4,0.0),tau)
    U =np.linalg.matrix_power(U_kim(n,np.pi/4,np.pi/4,h),tau)
    gens=[off+j for j in range(0,l,2)]
    g=lambda j: op_on(n,{j:Y,j+1:Z})
    # fix signs using the h=0 dynamics: tau-step maps g_j -> sigma * g_{j+tau}
    sig={}
    for j in gens:
        e=U0.conj().T@g(j)@U0; sig[j]=np.real(np.trace(e@g(j+tau)))/2**n
    signs={gens[0]:1.0}
    for j in gens[1:]: signs[j]=signs[j-2]*sig[j-2]*sig[j] if False else 1.0
    # choose signs s_j so that tau-evolved projector equals the shifted one: s_{j+tau} = s_j*sig_j
    s={}; 
    for j in gens: s[j]=1.0
    # consistent pattern along chain of shifts by tau (tau=2): s_{j+2}=s_j*sig_j
    for j in gens[1:]: s[j]=s[j-2]*sig[j-2]
    P=np.eye(2**n)
    for j in gens: P=P@((np.eye(2**n)+s[j]*g(j))/2)
    Xk=P.copy(); Ut=np.eye(2**n)
    for _ in range(1,k):
        Ut=U@Ut; Xk=(Ut.conj().T@P@Ut)@Xk
    return np.real(np.trace(Xk.conj().T@Xk))/2**n, 2.0**(-len(gens)), sig
for l in (2,4):
  for k in (2,3):
    if l+1+4*(k-1)>11: continue
    for h in (0.0,0.1,0.3,0.6):
        sv,p,sig=survival(l,2,k,h)
        print(f"l={l} k={k} h={h}: survival={sv:.5f}  p^k={p**k:.5f}  trap-pred={2.0**-(l//2+k-1):.5f}  shift-signs={[round(v,3) for v in sig.values()]}",flush=True)
