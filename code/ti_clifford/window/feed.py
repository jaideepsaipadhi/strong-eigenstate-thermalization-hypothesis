import sys;sys.path.insert(0,'/home/claude/win')
from wincert import *
def feed(Q,cellsets,out):
  f=open(out,'w');f.write(f"{Q.r} {len(cellsets)}\n")
  for c in Q.coef: f.write(f"{len(c)} "+' '.join(map(str,sorted(c)))+"\n")
  for cells in cellsets:
    s=Q.Bs(vec(Q,cells),R=120)
    f.write(' '.join(f"{len(t)} "+' '.join(map(str,sorted(t))) for t in s)+"\n")
  f.close()
