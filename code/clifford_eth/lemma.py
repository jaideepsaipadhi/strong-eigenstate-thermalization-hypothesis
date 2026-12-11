import sys;sys.path.insert(0,'/tmp/cl');from drive import *
import stim
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
tA=stim.Tableau.from_unitary_matrix(Va,endian='big');tB=stim.Tableau.from_unitary_matrix(Vb,endian='big')
L=400
T=stim.Tableau(L)
for j in range(0,L,2): T.append(tA,[j,j+1])
for j in range(1,L,2): T.append(tB,[j,(j+1)%L])
Ui=T.inverse()
def shift(p,s):
  q=stim.PauliString(L)
  for i in range(L):
    if p[i]: q[(i+s)%L]=p[i]
  return q
def cond_ok(word,s0,p=4,mmax=4):
  O=stim.PauliString(L);base=200
  for i,c in enumerate(word): O[base+s0+i]=c
  orb=[O]
  for t in range(3*p): orb.append(Ui(orb[-1]))
  return all(O.commutes(shift(orb[p*i],2*p*m)) for i in (1,2,3) for m in range(-mmax,mmax+1))
flagged=set((n,s0) for k,s0,n,f in threshold(Mmat(tA,tB))[1])
agree=0;tot=0;mism=[]
for k,s0,n,_ in strings(5):
  if k<4: continue
  c=cond_ok(n,s0);f=(n,s0) in flagged;tot+=1;agree+=(c==f)
  if c!=f: mism.append((n,s0,c,f))
print(f'Lemma conditions (p=4, i=1..3, |m|<=4) vs scanner flag: agree {agree}/{tot}; mismatches: {mism[:5]}')
