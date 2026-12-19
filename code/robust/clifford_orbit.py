# h=pi/4 KIM is Clifford: tau(Z_j)=Z_{j-1}X_jZ_{j+1}, tau(X_j)=Z_{j-1}Y_jZ_{j+1} (signs dropped).
# Find sublattices (p,q) with Z0 commuting with all T^{pa} tau^{qk} Z0.
import numpy as np
N=801; c=N//2; K=120
def tau(v):  # v=(x,z) binary arrays; linear map
    x,z=v; nx=np.zeros(N,int); nz=np.zeros(N,int)
    for j in np.nonzero(x)[0]:  # X_j -> Z Y Z : x_j, z_j, z_{j±1}
        nx[j]^=1; nz[j]^=1; nz[j-1]^=1; nz[(j+1)%N]^=1
    for j in np.nonzero(z)[0]:  # Z_j -> Z X Z
        nx[j]^=1; nz[j-1]^=1; nz[(j+1)%N]^=1
    return nx,nz
def sym(u,v): return (u[0]@v[1]+u[1]@v[0])%2
v0=(np.zeros(N,int),np.zeros(N,int)); v0[1][c]=1
orb=[v0]
for k in range(K): orb.append(tau(orb[-1]))
def shift(v,a): return (np.roll(v[0],a),np.roll(v[1],a))
comm=np.zeros((K+1,2*K+1),int)  # comm[k,a]= <Z0, T^a tau^k Z0>
for k in range(K+1):
    for a in range(-K,K+1): comm[k,a+K]=sym(v0,shift(orb[k],a))
for q in range(1,9):
    for p in range(1,17):
        ok=all(comm[k,a+K]==0 for k in range(0,K+1,q) for a in range(-K,K+1,p) if (k,a)!=(0,0))
        if ok: print("commuting sub-orbit: time step",q,"space step",p)
print("done")
# greedy anticommuting clique among {T^a tau^k Z0}, sorted by support size
cands=[(k,a) for k in range(K+1) for a in range(-K,K+1)]
vec={ka:shift(orb[ka[0]],ka[1]) for ka in cands}
def span(ka): return ka[0]
cands.sort(key=lambda ka:(ka[0],abs(ka[1])))
clique=[]
for ka in cands:
    if all(sym(vec[ka],vec[o])==1 for o in clique): clique.append(ka)
print("greedy clique size",len(clique),":",clique[:20])
for (A,B,C0,D0) in [(4,-2,1,0),(4,-2,3,0),(2,-1,1,0),(8,-4,1,0),(4,-2,1,-1)]:
    fam=[(A*m+C0,B*m+D0) for m in range(0,15) if 0<=A*m+C0<=K and abs(B*m+D0)<=K]
    M=np.array([[sym(vec[u],vec[w]) for w in fam] for u in fam])
    off=M[~np.eye(len(fam),dtype=bool)]
    print(f"family k={A}m+{C0}, a={B}m+{D0}: size {len(fam)}, fraction anticommuting pairs {off.mean():.3f}")
