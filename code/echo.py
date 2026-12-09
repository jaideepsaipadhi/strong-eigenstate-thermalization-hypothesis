# Loschmidt echo |<psi|U^n|psi>| on ring n, t=n, for product states in different bases (Z vs X vs Y), self-dual KIM
import numpy as np, sys
def run(n,h,basis):
    N=2**n; idx=np.arange(N); b=(idx[:,None]>>(n-1-np.arange(n)))&1; z=1-2*b
    ph=np.exp(-1j*(np.pi/4*(z*np.roll(z,-1,1)).sum(1)+h*z.sum(1)))
    k=(np.eye(2)-1j*np.array([[0,1],[1,0]]))/np.sqrt(2)
    one={'Z':np.array([1,0]),'X':np.array([1,1])/np.sqrt(2),'Y':np.array([1,1j])/np.sqrt(2)}[basis]
    psi=one
    for _ in range(n-1): psi=np.kron(psi,one)
    v=psi.astype(complex)
    for _ in range(n):
        v=ph*v
        v=v.reshape([2]*n)
        for j in range(n): v=np.moveaxis(np.tensordot(k,v,axes=([1],[j])),0,j)
        v=v.reshape(N)
    return abs(np.vdot(psi,v))
for h in [float(a) for a in sys.argv[1:]]:
    for B in 'ZXY':
        print(f'h={h} basis={B}',' '.join(f'n={n}:{run(n,h,B):.4f}' for n in range(5,13)),flush=True)
