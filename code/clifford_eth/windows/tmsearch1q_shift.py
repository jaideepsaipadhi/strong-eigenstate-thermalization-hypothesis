exec(open('s.py').read().split('TM=0')[0])
from collections import Counter
def sh(m): return (1<<(O+m))
random.seed(2); C=Counter(); ex=[]
for trial in range(500):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))],[(1<<O)|(1<<(O+2)),1<<(O+1)]][trial%3]
  seq=[];w=v[:]
  for n in range(1,37):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  if not any(seq): C['zero']+=1; continue
  ss=[s for s in range(1,13) if all(seq[s*k-1]==0 for k in range(1,36//s+1))]
  C[ss[0] if ss else None]+=1
  if not ss and len(ex)<3: ex.append(''.join(map(str,seq)))
print(C); print(*ex,sep='\n')
