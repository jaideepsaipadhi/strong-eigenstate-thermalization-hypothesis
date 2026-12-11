exec(open('/tmp/cl/mech2.py').read().split("from drive import *")[0])
from drive import *
def rank_window(MM,mmax,nmax=1500):
  chi=det_lam2(MM);C={k:chi.get(k,Z) for k in range(5)}
  W=[(i,m) for i in range(4) for m in range(-mmax,mmax+1)];r=[One,Z,Z,Z];vecs=[]
  for n in range(nmax):
    vecs.append([1 if m in r[i] else 0 for (i,m) in W])
    top=r[3];r=[pm(top,C[0]),pa(r[0],pm(top,C[1])),pa(r[1],pm(top,C[2])),pa(r[2],pm(top,C[3]))]
  return len(rref(np.array(vecs,dtype=np.uint8))[1]),len(W)
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
Mv=Mmat(stim.Tableau.from_unitary_matrix(Va,endian='big'),stim.Tableau.from_unitary_matrix(Vb,endian='big'))
MM=[[frozenset(Mv[r][c]) for c in range(4)] for r in range(4)]
for mmax in (1,2,3,4,6,8,10):
  rk,n=rank_window(MM,mmax,nmax=600+80*mmax);print(f'window |m|<={mmax}: rank {rk} / {n}  deficiency {n-rk}',flush=True)
