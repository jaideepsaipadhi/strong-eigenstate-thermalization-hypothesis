import numpy as np
from scipy.linalg import expm
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
def op(L,d):
  M=np.array([[1]],complex)
  for j in range(L): M=np.kron(M,d.get(j,I2))
  return M
for L in (3,5,7):
  # JW with parity X: a_j = (prod_{l<j} X_l) Z_j , b_j = (prod_{l<j} X_l) Y_j   (Hermitian Majoranas)
  a=[op(L,{**{l:X for l in range(j)},j:Z}) for j in range(L)]
  b=[op(L,{**{l:X for l in range(j)},j:Y}) for j in range(L)]
  Pi=op(L,{j:X for j in range(L)})
  # check X_j and Z_j Z_{j+1} as Majorana bilinears
  okX=all(np.allclose(op(L,{j:X}), -1j*a[j]@b[j]) or np.allclose(op(L,{j:X}),1j*a[j]@b[j]) for j in range(L))
  sgnX=[1 if np.allclose(op(L,{j:X}), -1j*a[j]@b[j]) else -1 for j in range(L)]
  ZZ=[op(L,{j:Z,(j+1)%L:Z}) for j in range(L)]
  coef=[]
  for j in range(L-1):
    B=1j*b[j]@a[j+1]; coef.append(1 if np.allclose(ZZ[j],B) else (-1 if np.allclose(ZZ[j],-B) else 0))
  Bw=1j*b[L-1]@a[0]
  wrap_is=['+Pi' if np.allclose(ZZ[L-1],Pi@Bw) else ('-Pi' if np.allclose(ZZ[L-1],-Pi@Bw) else '?')]
  print(f'L={L}: X_j = {sgnX[0]}*(-i a_j b_j) all j:{len(set(sgnX))==1}; Z_jZ_j+1 = {coef[0]}* i b_j a_j+1 (all {len(set(coef))==1}); wrap Z_L Z_1 = {wrap_is[0]} * i b_L a_1')
  U=op(L,{j:(I2-1j*X)/np.sqrt(2) for j in range(L)})@expm(-1j*np.pi/4*sum(ZZ))
  for s in (+1,-1):
    # Gaussian with wrap bilinear sign s (equals U on sector Pi = s * (sign in wrap_is))
    H=sum(ZZ[:L-1])+ (1 if wrap_is[0]=='+Pi' else -1)*s*Bw
    g=op(L,{j:(I2-1j*X)/np.sqrt(2) for j in range(L)})@expm(-1j*np.pi/4*H)
    gamma=a+b
    R=np.array([[np.trace(gamma[m].conj().T@g.conj().T@gamma[n]@g).real/2**L for n in range(2*L)] for m in range(2*L)])
    R2L=np.linalg.matrix_power(R,2*L); g2L=np.linalg.matrix_power(g,2*L)
    sec=(np.eye(2**L)+s*Pi)/2
    agree=np.allclose(sec@g@sec, sec@U@sec)
    print(f'   sector Pi={s:+d}: g = U on sector: {agree}; R^(2L)=1: {np.allclose(R2L,np.eye(2*L))}; g^(2L) = {np.round(g2L[0,0],6)}*1: {np.allclose(g2L,g2L[0,0]*np.eye(2**L))}')
