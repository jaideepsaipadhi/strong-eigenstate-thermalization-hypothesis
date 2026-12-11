import sys
sys.argv=['x','1.1','1']; exec(open('inf4.py').read().split('def env')[0])
import numpy as np
Ed=T(P,P,True)@T(R,R,True)
ev,VR=np.linalg.eig(Ed); i=np.argmax(np.abs(ev)); print('dominant eig',np.round(ev[i],8),' next |eig|',np.round(np.sort(np.abs(ev))[::-1][1:4],5))
evL,VL=np.linalg.eig(Ed.T); j=np.argmax(np.abs(evL))
r=VR[:,i].reshape(4,4,4); l=VL[:,j].reshape(4,4,4)
for name,t in (('right',r),('left',l)):
  for grp in ('bra|mpo,ket','bra,mpo|ket','bra,ket|mpo'):
    if grp=='bra|mpo,ket': M=t.reshape(4,16)
    elif grp=='bra,mpo|ket': M=t.reshape(16,4)
    else: M=np.transpose(t,(0,2,1)).reshape(16,4)
    print(name,grp,'singular values',np.round(np.linalg.svd(M,compute_uv=False)/np.linalg.svd(M,compute_uv=False)[0],4))
