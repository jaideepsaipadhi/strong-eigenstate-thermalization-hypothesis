exec(open('/tmp/cl/rank.py').read().split("for mmax in")[0])
chi=det_lam2(MM)
# Dt = 1 + chi3 t + chi2 t^2 + chi1 t^3 + t^4 ; f = 1/Dt as series in t: f_n Laurent polys in y
Nt=300;Dc=[One,chi[3],chi[2],chi[1],One]
f=[One]
for n in range(1,Nt):
  s=Z
  for j in range(1,5):
    if n-j>=0: s=pa(s,pm(Dc[j],f[n-j]))
  f.append(s)
def h(k): return np.array([1 if k in f[n] else 0 for n in range(Nt)],dtype=np.uint8)
def tshift(a,s):
  b=np.zeros_like(a)
  if s>=0: b[s:]=a[:len(a)-s]
  return b
for k in range(1,6):
  hits=[s for s in range(0,12) if (h(-k)==tshift(h(k),s)).all()]
  print(f'h_-{k} == t^s h_{k} for s in',hits)
# general relation search among h_{-K..K} with polynomial coeffs deg<=d
K=3;d=6;cols=[];lab=[]
for k in range(-K,K+1):
  for s in range(d+1): cols.append(tshift(h(k),s));lab.append((k,s))
A=np.array(cols).T[:Nt-10]
Rr,piv=rref(A.T.copy().T) if False else (None,None)
# nullspace of A (columns combos) via rref on A^T? do Gaussian on A columns: find combos x with A x = 0
M=A.copy()%2;nr,nc=M.shape;pivc=[];row=0
for c in range(nc):
  nz=[i for i in range(row,nr) if M[i,c]]
  if not nz: continue
  M[[row,nz[0]]]=M[[nz[0],row]]
  for i in range(nr):
    if i!=row and M[i,c]: M[i]^=M[row]
  pivc.append(c);row+=1
free=[c for c in range(nc) if c not in pivc]
print('relations among t^s h_k (|k|<=3, s<=6):',len(free))
for fcol in free[:8]:
  x={fcol}
  for r_,pc in enumerate(pivc):
    if M[r_,fcol]: x.add(pc)
  terms={}
  for c in x: k,s=lab[c];terms.setdefault(k,[]).append(s)
  print('   ',' + '.join(f"({'+'.join('t^'+str(s) for s in sorted(v))}) h_{k}" for k,v in sorted(terms.items())),'= 0')
