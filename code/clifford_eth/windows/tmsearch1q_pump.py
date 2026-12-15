import itertools
exec(open('s5base.py').read().split('TM=0')[0])
def sh(m): return (1<<(O+m))
random.seed(2); found=0
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  seq=[];w=v[:]
  for n in range(1,37):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  if not any(seq) or all(seq): continue
  if any(all(seq[s*k-1]==0 for k in range(1,36//s+1)) for s in range(1,13)): continue
  N=600
  for n in range(37,N+1):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  c=lambda n:seq[abs(n)-1] if n else 0
  res=[]
  for L in (1,2,3):
    for k in range(1,8):
      js=[j for j in range(12) if k*2**(L*j)<=N//2]
      if len(js)<3: continue
      ok=all(c(sum(d*k*2**(L*j) for d,j in zip(ds,js)))==1 for ds in itertools.product((-1,0,1),repeat=len(js)) if any(ds) and abs(sum(d*k*2**(L*j) for d,j in zip(ds,js)))<=N)
      if ok: res.append((L,k,len(js)))
  print(trial,'m',m,'pump cliques (L,k,size):',res[:4],flush=True)
  found+=1
  if found>=8: break
