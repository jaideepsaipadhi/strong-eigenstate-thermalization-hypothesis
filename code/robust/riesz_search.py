# For Pauli P in the Clifford KIM (h=pi/4): search Riesz families {sum eps_i b^i g0} (eps in {-1,0,1}, J levels) inside S_P.
import numpy as np, itertools, sys
J=int(sys.argv[1]); b=int(sys.argv[2]); names=sys.argv[3:]
def S_table(s,K):
    W=2*K+6; off=W
    x=np.zeros(2*W+1,np.int64); z=np.zeros(2*W+1,np.int64)
    for i,p in enumerate(s):
        if p in (1,2): x[off+i]=1
        if p in (2,3): z[off+i]=1
    vx_r=x[::-1].copy(); vz_r=z[::-1].copy()  # v(1/y)
    tab=np.zeros((K+1,2*W+1),np.uint8); wx,wz=x.copy(),z.copy()
    for k in range(K+1):
        if k>0:
            tx=np.convolve(wx,[1,1,1])[1:-1]%2; tz=np.convolve(wz,[1,1,1])[1:-1]%2
            wx,wz=(wx+wz)%2,(tx+tz+wz)%2
        c=(np.convolve(vx_r,wz)+np.convolve(vz_r,wx))%2   # coefficient of y^a at index a+2W
        tab[k]=c[W:3*W+1]
    return tab,off
for name in names:
    s=tuple("IXYZ".index(c) for c in name)
    best=None
    TAB,OFF=S_table(s,1500)
    for q in range(0,9):
        for r in range(-8,9):
            if (q,r)==(0,0) or q<0 or (q==0 and r<0): continue
            kmax=q*sum(b**i for i in range(J))
            if kmax>1500: continue
            if best is None or True:
                tab,off=TAB,OFF
            ok=True
            for eps in itertools.product((-1,0,1),repeat=J):
                n=sum(e*b**i for i,e in enumerate(eps))
                if n==0: continue
                k,a=q*n,r*n
                if k<0: k,a=-k,-a
                if k==0 and a<0: a=-a
                if abs(a)>=tab.shape[1]//2-2 or not tab[k][off+a]: ok=False; break
            if ok: best=(q,r); break
        if best: break
    print(f"{name}: Riesz family (base {b}, depth {J}) along direction {best}",flush=True)
