import sys
sys.argv=['x',sys.argv[1],'1']; exec(open('inf4.py').read().split('def env')[0])
import numpy as np
np.set_printoptions(precision=3,suppress=True,linewidth=150)
Ed=T(P,P,True)@T(R,R,True)
ev,VR=np.linalg.eig(Ed); i=np.argmax(np.abs(ev)); r=VR[:,i].reshape(4,4,4)  # [bra,mpo,ket]
M=np.array([[1,-e(2*h),1j*s2*s(h)*e(3*h),s2*c(h)*e(-3*h)],[-e(-4*h),-e(-2*h),s2*c(h)*e(-h),1j*s2*s(h)*e(-7*h)],[0,s2*e(-2*h),1,e(-6*h)],[s2*e(6*h),0,e(8*h),-e(2*h)]])/2
V=Q@M
for k in range(4):
  Wk=r[:,k,:]   # bra x ket
  sv=np.linalg.svd(Wk,compute_uv=False)
  print('mpo',k,'block sv',np.round(sv/np.max(np.abs(r)),4))
# test relation of blocks to V: Wk = alpha * Vdag*diag? compute Wk @ V and V^dag @ Wk
for k in range(4):
  Wk=r[:,k,:]; 
  if np.linalg.norm(Wk)<1e-9: continue
  print('block',k,' V^dag W (normalized):\n',np.round(V.conj().T@Wk/np.abs(V.conj().T@Wk).max(),3))
