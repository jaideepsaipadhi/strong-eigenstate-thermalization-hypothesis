import numpy as np,sys
exec(open('dual4.py').read().split("N=n**4")[0].replace("t=int(sys.argv[1])","t=int(sys.argv[1])"))
N=n**4; M=np.array([mv(e) for e in np.eye(N)]).T
w,R=np.linalg.eig(M); L=np.linalg.inv(R)   # rows of L = left eigvecs, L@R=I
a=np.abs(w); fix=np.where(a>.999)[0]; lam2=np.max(a[a<.999]); slow=np.where(np.abs(a-lam2)<1e-6)[0]
zd=np.array([1-2*((s>>0)&1) for s in range(n)])  # Z on dual site 0 (time slot 0)
one=np.ones(n)
def ins(pat): # pat over 4 replicas: 1 -> Z, 0 -> identity
    f=[zd if p else one for p in pat]; return np.einsum('i,j,k,l->ijkl',*f).ravel()
for pat in [(1,0,1,0),(1,1,0,0),(1,0,0,1),(1,1,1,1)]:
    D=ins(pat)
    C=L[slow]@(D[:,None]*R[:,fix])          # slow <- insertion <- fixed
    B=L[fix]@(D[:,None]*R[:,fix])           # fixed <- insertion <- fixed (pairing-to-pairing)
    print(t,pat,'|slow-coupling| max %.3e   |fixed-coupling| max %.3e  (#fix %d, #slow %d, lam2 %.4f)'%(np.abs(C).max(),np.abs(B).max(),len(fix),len(slow),lam2))
