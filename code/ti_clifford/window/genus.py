import sys,random;sys.path.insert(0,'.')
exec(open('lin_rand.py').read().split("D=int(sys.argv[1])")[0])
from fractions import Fraction
def hull(pts):
  pts=sorted(set(pts))
  if len(pts)<3: return pts
  def cr(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
  lo=[];up=[]
  for p in pts:
    while len(lo)>=2 and cr(lo[-2],lo[-1],p)<=0: lo.pop()
    lo.append(p)
  for p in reversed(pts):
    while len(up)>=2 and cr(up[-2],up[-1],p)<=0: up.pop()
    up.append(p)
  return lo[:-1]+up[:-1]
from math import gcd
def interior(poly):
  n=len(poly);A2=0;B=0
  for i in range(n):
    x1,y1=poly[i];x2,y2=poly[(i+1)%n];A2+=x1*y2-x2*y1;B+=gcd(abs(x2-x1),abs(y2-y1))
  A2=abs(A2);return (A2-B+2)//2   # Pick: I = A - B/2 + 1
for D in (4,8,12,16):
  rows=[]
  for t in range(10):
    M=circuit(D);r=analyse(M)
    if r is None: continue
    Q=QCA(M);pts=[(4,0)]+[(k,e) for k,S in enumerate(Q.coef) for e in S]
    g=interior(hull(pts))
    rows.append((g,r['dinv'],r['dKVinv']))
  print('depth',D,'(genus bound g, dim V_inv, dim K∩V_inv):',sorted(rows))
