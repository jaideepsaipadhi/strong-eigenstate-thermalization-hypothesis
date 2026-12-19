import sys;sys.path.insert(0,'.')
exec(open('degen.py').read().split("res=defaultdict(Counter)")[0])
found=[]
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  if cnt!=15: continue
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  refl=all(frozenset(-e for e in v)==v for v in chi.values())
  mono=any(tdivmod_monic(chi,m,s) for m in range(1,13) for s in range(-3*m,3*m+1))
  if not refl and not mono: found.append((M,chi))
print(len(found))
Mx,chi=found[0]
print('chi:',{k:sorted(v) for k,v in chi.items()})
Q=QCA(Mx)
for m in (1,2,4,8,3,15):
  v=vec(Q,[(tuple((m>>i)&1 for i in range(2)),tuple((m>>(2+i))&1 for i in range(2)))])
  x=v;seq=[]
  for n in range(1,129):
    x=Q.step(x);seq.append(Q.form(v,x))
  steps=[p for p in (1,2,3,4,6,8,12,16) if all(seq[k*p-1]==0 for k in range(1,128//p+1))]
  print('v',m,'chain steps',steps,''.join(map(str,seq[:64])))
print('--- palindromic test of B_n for single-cell strings ---')
import numpy as np
M1=np.array([[len(Mx[i][j])%2 for j in range(4)] for i in range(4)])
for m in (1,2,4,8,3,15,6,12):
  v=vec(Q,[(tuple((m>>i)&1 for i in range(2)),tuple((m>>(2+i))&1 for i in range(2)))])
  B=Q.Bs(v,R=60)
  pal=[frozenset(-e for e in b)==b for b in B]
  u=np.array([(m>>i)&1 for i in range(4)]);J=np.array([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
  per=[int(u@J@np.linalg.matrix_power(M1,n)@u)%2 for n in range(1,13)]
  print('v',m,'B_n palindromic',pal,' omega(v,M(1)^n v) n=1..12:',''.join(map(str,per)))
print('--- search constant A with CT(B_n)=v^T J A^n v for all single-cell v, n<=24 ---')
seqs={}
for m in range(1,16):
  v=vec(Q,[(tuple((m>>i)&1 for i in range(2)),tuple((m>>(2+i))&1 for i in range(2)))])
  x=v;s=[]
  for n in range(1,25): x=Q.step(x);s.append(Q.form(v,x))
  seqs[m]=s
J=np.array([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
hits=[]
for code in range(65536):
  A=np.array([[(code>>(4*i+j))&1 for j in range(4)] for i in range(4)])
  P=np.eye(4,dtype=int);ok=True
  pw=[]
  for n in range(24): P=(P@A)%2;pw.append(P.copy())
  for m,s in seqs.items():
    u=np.array([(m>>i)&1 for i in range(4)])
    if any(int(u@J@pw[n]@u)%2!=s[n] for n in range(24)): ok=False;break
  if ok: hits.append(code)
print('matching A count',len(hits))
if hits:
  A=np.array([[(hits[0]>>(4*i+j))&1 for j in range(4)] for i in range(4)]);print(A);
  print('A symplectic?', ((A.T@J@A)%2==J).all(), ' M(1)=',M1.tolist())
