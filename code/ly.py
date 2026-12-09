# Echo amplitude A(h) = <0|U_h^t|0> as a Laurent polynomial in z=e^{ih} (exponents in -Lt..Lt). Recover coefficients by FFT, find zeros.
import numpy as np, sys
def amp(n,h,T):
    N=2**n; idx=np.arange(N); b=(idx[:,None]>>(n-1-np.arange(n)))&1; z=1-2*b
    ph=np.exp(-1j*(np.pi/4*(z*np.roll(z,-1,1)).sum(1)+h*z.sum(1)))
    k=(np.eye(2)-1j*np.array([[0,1],[1,0]]))/np.sqrt(2)
    v=np.zeros(N,complex); v[0]=1; psi=v.copy()
    for _ in range(T):
        v=ph*v; v=v.reshape([2]*n)
        for j in range(n): v=np.moveaxis(np.tensordot(k,v,axes=([1],[j])),0,j)
        v=v.reshape(N)
    return np.vdot(psi,v)
n=int(sys.argv[1]); T=int(sys.argv[2]); D=n*T; K=2*D+2
hs=2*np.pi*np.arange(K)/K
vals=np.array([amp(n,h,T) for h in hs])
# A(h)=sum_m c_m e^{-i h m}, m in -D..D  (phase e^{-ih sum z})
c=np.fft.fft(vals)/K   # c[k] ~ coefficient of e^{-i h k} with k mod K
coef=np.array([c[m%K] for m in range(-D,D+1)])
coef[np.abs(coef)<1e-12]=0
nz=np.nonzero(coef)[0]; print('nonzero exponents step:',np.unique(np.diff(nz))[:3],'count',len(nz))
# polynomial in w = e^{-ih*2} (exponents step 2): p(w)=sum c_{-D+2j} w^j
p=coef[nz[0]:nz[-1]+1:2][::-1]
r=np.roots(p)
mod=np.abs(r)
print(f'n={n} T={T}: deg {len(p)-1}; |zeros| quantiles:',np.round(np.quantile(mod,[0,.1,.25,.5,.75,.9,1]),3))
# zeros near unit circle and their angles (in h units: w=e^{-2ih} -> h = -arg(w)/2 mod pi)
near=r[np.abs(mod-1)<0.05]; hz=np.sort(np.mod(-np.angle(near)/2,np.pi))
print('zeros within .05 of unit circle:',len(near),' their h (mod pi):',np.round(hz,3))
grid=np.linspace(0,np.pi/2,9); print('|A| on grid h=0..pi/2:',np.round([abs(amp(n,h,T)) for h in grid],3))
