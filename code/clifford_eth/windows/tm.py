import numpy as np
def run(D0,D1,x,msb):
  D=[np.array(D0),np.array(D1)];out={}
  for l in [(1,0),(0,1),(1,1)]:
    s=[]
    for n in range(1,64):
      b=bin(n)[2:]; b=b if msb else b[::-1]
      v=np.array(x)
      for ch in b: v=D[int(ch)]@v%2
      s.append(int(np.dot(l,v)%2))
    out[l]=''.join(map(str,s))
  return out
for msb in (0,1):
  print('S3',msb,run([[1,1],[0,1]],[[0,1],[1,0]],(1,0),msb))
  print('TM',msb,run([[1,0],[0,1]],[[0,1],[1,0]],(1,0),msb))
