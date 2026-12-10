# Open chain, odd length N, uniform couplings:  H = J sum Z_j Z_{j+1} + hx sum X_j + hz sum_{j at odd distance from the centre} Z_j
# Rainbow state about the centre c: |x>_c, pairs (c-k,c+k): singlet (k odd), |00>-|11> (k even).  Claim: H psi = x*hx psi for every J, hx, hz.
import numpy as np
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def ap(psi,ops,N):
    v=psi.reshape([2]*N)
    for j,o in ops:v=np.moveaxis(np.tensordot(o,np.moveaxis(v,j,0),axes=(1,0)),0,j)
    return v.reshape(-1)
def rainbow(N):
    c=N//2;facs=[(np.array([1,1])/np.sqrt(2),[c])]
    for k in range(1,c+1):
        facs.append(((np.array([0,1,-1,0]) if k%2==1 else np.array([1,0,0,-1]))/np.sqrt(2),[c-k,c+k]))
    psi=np.array([1.+0j]);order=[]
    for t,s in facs:psi=np.kron(psi,t.reshape(-1));order+=s
    return np.transpose(psi.reshape([2]*N),np.argsort(order)).reshape(-1)
def Hmat(N,J,hx,hz):
    c=N//2;D=2**N;idx=np.arange(D);bits=(idx[:,None]>>np.arange(N-1,-1,-1))&1;zs=1-2*bits
    H=np.diag((J*(zs[:,:-1]*zs[:,1:]).sum(1)+hz*sum(zs[:,j] for j in range(N) if (j-c)%2==1)).astype(float))
    for j in range(N):
        fl=idx^(1<<(N-1-j));H[fl,idx]+=hx
    return H
J,hx,hz=0.83,0.61,0.47
for N in (9,11,13,17):
    psi=rainbow(N);c=N//2;Hp=np.zeros_like(psi)
    for j in range(N-1):Hp+=J*ap(psi,[(j,Z),(j+1,Z)],N)
    for j in range(N):
        Hp+=hx*ap(psi,[(j,X)],N)
        if (j-c)%2==1:Hp+=hz*ap(psi,[(j,Z)],N)
    print('N=%d: ||H psi - hx psi|| = %.1e ; <X_centre> = %.3f ; <X> at centre+1, +2: %.3f, %.3f'%(N,np.linalg.norm(Hp-hx*psi),np.vdot(psi,ap(psi,[(c,X)],N)).real,np.vdot(psi,ap(psi,[(c+1,X)],N)).real,np.vdot(psi,ap(psi,[(c+2,X)],N)).real))
for N in (9,11):
    H=Hmat(N,J,hx,hz);w,V=np.linalg.eigh(H);near=np.where(abs(w-hx)<1e-8)[0];c=N//2
    Xc=np.real(np.einsum('ij,ij->j',V.conj(),np.array([ap(V[:,k].astype(complex),[(c,X)],N) for k in range(V.shape[1])]).T))
    # level statistics in the mirror-even sector is mixed here; report the unresolved gap ratio and the distribution of <X_c>
    s=np.diff(w);s=s[s>1e-10];r=np.minimum(s[1:],s[:-1])/np.maximum(s[1:],s[:-1])
    mid=slice(len(w)//4,3*len(w)//4)
    print('N=%d: levels at E = hx exactly: %d (index %d of %d) ; <X_c> over the middle half of the spectrum: rms %.3f, max |.| %.3f ; unresolved <r> = %.3f (two mixed mirror sectors of GOE give about 0.42, Poisson 0.386)'%(N,len(near),near[0] if len(near) else -1,len(w),np.sqrt((Xc[mid]**2).mean()),abs(Xc[mid]).max(),r.mean()))
