import sys
exec(open('inf4.py').read().split('basis=[]')[0])
import itertools, numpy as np
w=int(sys.argv[3])
# window = w single sites with generic tensor: represent as product of w site tensors with bond D? use full window tensor W[s1..sw] (D x D): build transfer by treating window as one 'site' of dim 2^w with MPO applied to each of its w sites
def Twin(ket,bra,mpo):
  # ket,bra: arrays (2^w, D, D)
  kt=ket.reshape([2]*w+[D,D]); bt=bra.reshape([2]*w+[D,D])
  if not mpo:
    M=np.einsum('sab,scd->acbd',bra.conj(),ket); return M.reshape(D*D,D*D)
  # apply MPO O2 on each of w physical legs sequentially: build effective MPO for w sites
  Mo=O2  # (k,l,s,t)
  for _ in range(w-1):
    Mo=np.einsum('klst,lmuv->kmsutv',Mo,O2); sh=Mo.shape
    Mo=Mo.reshape(sh[0],sh[1],sh[2]*sh[3],sh[4]*sh[5])
  M=np.einsum('sab,klst,tcd->akcbld',bra.conj(),Mo,ket); sh=M.shape
  return M.reshape(sh[0]*sh[1]*sh[2],sh[3]*sh[4]*sh[5])
dim=2**w*D*D; basis=[]
for k in range(dim):
  Wt=np.zeros(dim,complex); Wt[k]=1; basis.append(Wt.reshape(2**w,D,D))
EnvU=env(True); Env0=env(False)
A=np.array([[np.trace(Twin(basis[j],basis[i],True)@EnvU) for j in range(dim)] for i in range(dim)])
Gm=np.array([[np.trace(Twin(basis[j],basis[i],False)@Env0) for j in range(dim)] for i in range(dim)])
ev,Vv=np.linalg.eigh(Gm); Gh=Vv@np.diag(np.sqrt(np.maximum(ev,1e-300)))@Vv.conj().T; Ghi=np.linalg.inv(Gh)
Tn=Gh@np.linalg.solve(Gm,A)@Ghi   # T in orthonormal coordinates
sv=np.linalg.svd(Tn,compute_uv=False); eg=np.abs(np.linalg.eigvals(Tn))
print(f"h={h} w={w}: sv distinct",np.unique(np.round(sv,6)),"| |eig| distinct",np.unique(np.round(eg,6)),
 "| ||T^k||",[round(np.linalg.norm(np.linalg.matrix_power(Tn,k),2),6) for k in (1,2,3,4)])
