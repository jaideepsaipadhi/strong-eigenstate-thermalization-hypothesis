import numpy as np, itertools
H=np.array([[1,2+1j,0,1],[2-1j,-1,3,1j],[0,3,2,1-1j],[1,-1j,1+1j,0]])/3
G=(np.eye(4)-1j*H)@np.linalg.inv(np.eye(4)+1j*H)
import sys; L=int(sys.argv[1]) if len(sys.argv)>1 else 6; N=2**L
def bond(a,b):
    M=np.zeros((N,N),complex)
    for s in range(N):
        bits=[(s>>(L-1-k))&1 for k in range(L)]; cin=2*bits[a]+bits[b]
        for co in range(4):
            nb=bits[:]; nb[a],nb[b]=co>>1,co&1
            M[sum(nb[k]<<(L-1-k) for k in range(L)),s]+=G[co,cin]
    return M
We=np.linalg.multi_dot([bond(2*k,2*k+1) for k in range(L//2)]); Wo=np.linalg.multi_dot([bond(2*k+1,(2*k+2)%L) for k in range(L//2)])
M=np.linalg.matrix_power(We@Wo,2)
E,R=np.linalg.eig(M)
# cluster
order=np.argsort(np.angle(E)); E=E[order]; R=R[:,order]
cl=[[0]]
for k in range(1,N):
    if abs(E[k]-E[cl[-1][0]])<1e-8: cl[-1].append(k)
    else: cl.append([k])
if abs(E[0]-E[cl[-1][0]])<1e-8 and len(cl)>1: cl[0]+=cl.pop()
dims=[len(c) for c in cl]; print("dims",sorted(dims,reverse=True)[:8],"n",len(cl))
cent=[E[c[0]] for c in cl]
print("min sep",min(abs(a-b) for a,b in itertools.combinations(cent,2)))
print("max residual",max(np.linalg.norm(M@R[:,k]-E[k]*R[:,k]) for k in range(N)))
def maxs2(v):
    v=v/np.linalg.norm(v); return max(np.linalg.svd(v.reshape(2**c,-1),compute_uv=False)[1] for c in range(1,L))
print("simple min",min(maxs2(R[:,c[0]]) for c in cl if len(c)==1))
np.save('/tmp/w6.npy',[0])
for c in cl:
    if len(c)>1:
        Q,_=np.linalg.qr(R[:,c]); 
        # random sampling lower bound heuristic
        best=min(maxs2(Q@ (np.random.randn(len(c))+1j*np.random.randn(len(c)))) for _ in range(2000))
        print("deg",len(c),"sampled min",best)
