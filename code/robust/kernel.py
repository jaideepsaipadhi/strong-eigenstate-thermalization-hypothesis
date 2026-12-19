import numpy as np
R=4096;K=2*R;off=K
prev=np.zeros(2*K+1,np.uint8); cur=np.zeros(2*K+1,np.uint8); cur[off]=1; c=np.zeros(R+1,int)
for k in range(1,K+1):
    if k%2==0: c[k//2]=cur[off+k//2]
    prev,cur=cur,(np.convolve(cur,np.ones(3,np.uint8))[1:-1]+prev)%2
np.save("cline.npy",c)
L=200
def sub(e,r): return tuple(c[(2**e)*n+r] for n in range(0,L)) if True else None
c[0]=0  # c(0): treat
kern={}; queue=[(0,0)]; names={}
while queue:
    e,r=queue.pop(0)
    if (2**e)*(L-1)+r>R: continue
    sq=sub(e,r)
    if sq in names: continue
    names[sq]=(e,r)
    for b in (0,1): queue.append((e+1,r+b*2**e))
    if len(names)>40: break
print("2-kernel size (truncated check):",len(names))
for sq,(e,r) in names.items(): print((e,r), "".join(map(str,sq[:40])))
