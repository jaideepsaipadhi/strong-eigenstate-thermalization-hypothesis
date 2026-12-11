import sys;sys.path.insert(0,'/tmp/th');from orb import *
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
Tm=2048;L=4*Tm+8
for on,sp in [('Z0Z1',[(0,0,1),(1,0,1)]),('X0',[(0,1,0)]),('Z0',[(0,0,1)]),('Z0Z1Z2',[(0,0,1),(1,0,1),(2,0,1)])]:
  x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8)
  for j,a,b in sp:x[j+2*Tm]=a;z[j+2*Tm]=b
  O=orbit(x,z,Va,Vb,L,Tm).astype(np.int64)
  a=(O[0,:L]@O[:,L:].T+O[0,L:]@O[:,:L].T)%2; s=1-2*a; s[0]=1
  out=[]
  for T in (64,128,256,512,1024,2048):
    seq=np.concatenate([s[:T][::-1],s[1:T]])         # lags -(T-1)..(T-1)
    F=np.abs(np.fft.fft(seq,16*len(seq))).max()
    # exact lambda_max of Toeplitz sign matrix
    idx=np.arange(T);lam=np.linalg.eigvalsh(s[np.abs(idx[:,None]-idx[None,:])].astype(float))[-1]
    out.append(f"T{T}: sup/√T={F/np.sqrt(T):.2f} lam/√T={lam/np.sqrt(T):.2f} eps<={np.sqrt(lam/T):.3f}")
  print(on);print('  '+'\n  '.join(out))
# 2-kernel size of a (automaticity test) on Z0Z1
x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8);z[2*Tm]=z[2*Tm+1]=1
O=orbit(x,z,Va,Vb,L,Tm).astype(np.int64);a=(O[0,:L]@O[:,L:].T+O[0,L:]@O[:,:L].T)%2
ker=set();frontier=[(1,0)]
while frontier and len(ker)<200:
  m,r=frontier.pop();n=(Tm-1-r)//m+1
  if n<40: continue
  key=tuple(a[r::m][:40])
  if key in ker: continue
  ker.add(key);frontier+=[(2*m,r),(2*m,r+m)]
print('2-kernel (prefix-40 classes) size:',len(ker))
