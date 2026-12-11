exec(open('/tmp/cl/rank.py').read().split("for mmax in")[0])
def nullvecs(MM,mmax,nmax=800):
  chi=det_lam2(MM);C={k:chi.get(k,Z) for k in range(5)}
  W=[(i,m) for i in range(4) for m in range(-mmax,mmax+1)];r=[One,Z,Z,Z];vecs=[]
  for n in range(nmax):
    vecs.append([1 if m in r[i] else 0 for (i,m) in W])
    top=r[3];r=[pm(top,C[0]),pa(r[0],pm(top,C[1])),pa(r[1],pm(top,C[2])),pa(r[2],pm(top,C[3]))]
  Rr,piv=rref(np.array(vecs,dtype=np.uint8));free=[j for j in range(len(W)) if j not in piv];out=[]
  for f in free:
    x=np.zeros(len(W),dtype=np.uint8);x[f]=1
    for k,pc in enumerate(piv): x[pc]=Rr[k,f]
    out.append(' + '.join(f'[y^{W[j][1]}]r{W[j][0]}' for j in np.nonzero(x)[0]))
  return out,chi
for w in (1,2):
  out,chi=nullvecs(MM,w);print('W=',w);[print('   ',o,'= 0 for all n') for o in out]
print('chi coeffs:',{k:show(chi[k]) for k in chi})
