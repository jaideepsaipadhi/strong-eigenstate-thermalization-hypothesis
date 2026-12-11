import sys
exec(open('inflow.py').read().split('m=(w-1)//2')[0])
m=(w-1)//2; Mm=np.linalg.matrix_power(M,m); u,s,vh=np.linalg.svd(Mm); R=u[:,:2]
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]).astype(complex)
def red(vec,sites):
  v=np.moveaxis(vec.reshape([2]*w),sites,list(range(len(sites)))).reshape(2**len(sites),-1); return v@v.conj().T
for i in range(2):
  v=R[:,i]
  print('vec',i,'single-site purity',[round(np.real(np.trace(red(v,[j])@red(v,[j]))),3) for j in range(w)],
        'pair purities',[round(np.real(np.trace(red(v,[a,b])@red(v,[a,b]))),3) for a in range(w) for b in range(a+1,w)])
