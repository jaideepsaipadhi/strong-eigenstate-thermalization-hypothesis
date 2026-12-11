import numpy as np, sys
h=float(sys.argv[1]); L=12
e=lambda t: np.exp(1j*t); s2=np.sqrt(2); c,s=np.cos,np.sin
uR=e(-2*h)*np.diag([e(4*h),e(-4*h),1,1])
uL=e(-2*h)*np.array([[c(2*h),1j*s(2*h),0,0],[1j*s(2*h),c(2*h),0,0],[0,0,e(2*h),0],[0,0,0,e(6*h)]])
Q=0.5*np.array([[1,-e(2*h),-1j*s2*s(h)*e(3*h),s2*c(h)*e(-3*h)],[-1,-e(2*h),s2*c(h)*e(3*h),-1j*s2*s(h)*e(-3*h)],[0,s2,1,e(-6*h)],[s2,0,e(4*h),-e(-2*h)]])
K4={(a,b):0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)}
idx=np.arange(2**L); bits=np.array([(idx>>(L-1-j))&1 for j in range(L)]); sg=1-2*bits
def mps_dimer(Kt):
  psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(4,dtype=complex)
    for d in range(L//2): M=M@Kt[(bits[2*d][i],bits[2*d+1][i])]
    psi[i]=np.trace(M)
  return psi/np.linalg.norm(psi)
X=np.array([[0,1],[1,0]],complex);K=(np.eye(2)-1j*X)/s2;F=np.diag([e(-h),e(h)]);G=K@F
def ising(bonds): return np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in bonds))
def Uf(v):
  v=(ising(range(L))*v).reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
E2=(np.eye(4)+1j*np.kron(X,X))/s2; SW=np.eye(4)[[0,2,1,3]]
W=SW@E2@np.kron(K@F,K@F)
def apply2(v,Wm,a,b):
  v=v.reshape([2]*L); v=np.moveaxis(v,[a,b],[0,1]); sh=v.shape
  v=(Wm@v.reshape(4,-1)).reshape(sh); return np.moveaxis(v,[0,1],[a,b]).reshape(-1)
def spec(v,region):
  v=np.moveaxis(v.reshape([2]*L),region,list(range(len(region)))).reshape(2**len(region),-1)
  sv=np.linalg.svd(v,compute_uv=False)**2; return np.sort(sv)[::-1][:8]
def test(psi,name):
  print(name,' U^2 eigen check |<psi|U^2psi>|=',round(abs(np.vdot(psi,Uf(Uf(psi)))),6))
  for parity in (0,1):   # S' bonds start at parity
    Sbonds=[j for j in range(L) if j%2!=parity]
    phi=ising(Sbonds).conj()*0+ising(Sbonds)*psi   # phi = I_S psi
    a=parity+1; region=list(range(a,a+6))          # boundaries at bonds (a-1,a) and (a+5,a+6): both S' (start parity)
    w=apply2(apply2(phi,W,a-1,a),W,(a+5)%L,(a+6)%L)
    d=np.max(np.abs(spec(phi,region)-spec(w,region)))
    print(f'   S\' parity {parity}: max |spec diff| = {d:.2e}')
test(mps_dimer(K4),'Psi4')
rng=np.random.default_rng(0); Kr={k:rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for k in K4}
test(mps_dimer(Kr),'random dimer MPS')
