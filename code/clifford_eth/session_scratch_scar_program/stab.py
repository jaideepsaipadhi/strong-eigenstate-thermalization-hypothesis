import numpy as np, itertools
h=1.1; L=6
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
P={'I':I,'X':X,'Y':Y,'Z':Z}
def op(d):
  M=np.array([[1]],complex)
  for j in range(L): M=np.kron(M,d.get(j,I))
  return M
idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
zz=np.diag(np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L))))
G=(I-1j*X)/np.sqrt(2)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
U=op({j:G for j in range(L)})@zz
c,s=np.cos(2*h),np.sin(2*h); Yt=c*Y+s*X
def decomp(M,tol=1e-9):
  out=[]
  for w in itertools.product('IXYZ',repeat=L):
    if sum(ch!='I' for ch in w)>4: continue
    co=np.trace(op({j:P[ch] for j,ch in enumerate(w)}).conj().T@M)/2**L
    if abs(co)>tol: out.append((''.join(w),np.round(co,4)))
  return out
a,b=2,3
for name,S in [('S1=Y_aZ_b',op({a:Y,b:Z})),('S2=Z_a Yt_b',op({a:Z,b:Yt}))]:
  print(name,'-> U S U^dag:',decomp(U@S@U.conj().T))
