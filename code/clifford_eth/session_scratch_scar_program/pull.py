import numpy as np, itertools
h=1.1; L=7   # sites 0..6 on ring; use positions: pair(a,b)=(1,2) etc
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
P={'I':I,'X':X,'Y':Y,'Z':Z}
def op(d):
  M=np.array([[1]],complex)
  for j in range(L): M=np.kron(M,d.get(j,I))
  return M
idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
zz=np.diag(np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L))))
G=(I-1j*X)/np.sqrt(2)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
U=op({j:G for j in range(L)})@zz; U2=U@U
c,s=np.cos(2*h),np.sin(2*h); Yt=c*Y+s*X
def decomp(M,tol=1e-8):
  out=[]
  for w in itertools.product('IXYZ',repeat=L):
    if sum(ch!='I' for ch in w)>3: continue
    co=np.trace(op({j:P[ch] for j,ch in enumerate(w)}).conj().T@M)/2**L
    if abs(co)>tol: out.append((''.join(w),np.round(co,4)))
  return out
# time-2 stabilizers of pair (a,b)=(2,3): S_L=Y2 Z3, S_R=Z2 Yt3 ; pull back: U2^dag S U2
for n,S in [('Y2Z3',op({2:Y,3:Z})),('Z2Yt3',op({2:Z,3:Yt}))]:
  print(n,'pulled back 2 steps:',decomp(U2.conj().T@S@U2))
