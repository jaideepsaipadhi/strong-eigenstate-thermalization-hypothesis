exec(open('dw.py').read().split('# sanity')[0])
def window_basis(s,w):
  B=[]
  for b in range(2**w):
    f=np.zeros(2**w,complex); f[b]=1
    lst=[(tuple((s+i)%L for i in range(w)),f)]+[(((s+w+2*m)%L,(s+w+1+2*m)%L),pair) for m in range((L-w)//2)]
    B.append(place(lst))
  return B
for w in (1,3,5):
  S=np.array([b for s in range(L) for b in window_basis(s,w)]).T
  Q,R=np.linalg.qr(S); r=np.sum(np.abs(np.diag(R))>1e-9); Q=Q[:,:r]
  M=np.array([U(U(Q[:,i])) for i in range(r)]).T
  sv=np.linalg.svd(Q.conj().T@M,compute_uv=False)
  print('window',w,'dim',r,'top weights',np.round(sv[:4]**2,6))
