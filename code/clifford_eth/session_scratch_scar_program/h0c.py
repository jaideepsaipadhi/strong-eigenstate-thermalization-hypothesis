import numpy as np
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);K=(I2-1j*X)/np.sqrt(2)
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (3,4,5,6,7,9):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  d=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
  U=kronall(K,L)*d[None,:]; P=np.eye(2**L,dtype=complex)
  for n in range(1,8*L+1):
    P=P@U
    if np.allclose(P,P[0,0]*np.eye(2**L),atol=1e-9): print(f'L={L}: smallest n with U0^n prop to I: n={n} (= {n/L:.2f} L), scalar {np.round(P[0,0],6)}'); break
  # F2 rank of movers R_j=Y_j Z_{j+1}, L_j=Z_{j-1}Y_j  (x|z) vectors
  rows=[]
  for j in range(L):
    v=np.zeros(2*L,int); v[j]=1; v[L+j]=1; v[L+(j+1)%L]^=1; rows.append(v)
    w=np.zeros(2*L,int); w[j]=1; w[L+j]=1; w[L+(j-1)%L]^=1; rows.append(w)
  A=np.array(rows)%2; r=0; A=A.copy()
  for col in range(2*L):
    piv=[i for i in range(r,len(A)) if A[i,col]]
    if not piv: continue
    A[[r,piv[0]]]=A[[piv[0],r]]
    for i in range(len(A)):
      if i!=r and A[i,col]: A[i]^=A[r]
    r+=1
  print(f'      F2 rank of the 2L movers: {r} of {2*L}')
