exec(open('s.py').read().split('TM=0')[0])
from collections import Counter
random.seed(1); C=Counter(); ex={}
for trial in range(600):
  M=rnd(); v=[1<<O, (1<<O)|(1<<(O+1))] if trial%2 else [1<<O,0]
  seq=[];w=v[:]
  for n in range(1,49):
    w=[mul(M[0][0],w[0])^mul(M[0][1],w[1]),mul(M[1][0],w[0])^mul(M[1][1],w[1])]
    seq.append(ct(v,w))
  if not any(seq): continue
  s=min(s for s in range(1,25) if all(seq[s*k-1]==0 for k in range(1,48//s+1)))
  tr=M[0][0]^M[1][1]
  C[s]+=1; ex.setdefault(s,(''.join(map(str,seq[:24])),bin(tr>>(O-8))))
print(C);[print(k,ex[k]) for k in sorted(ex)]
