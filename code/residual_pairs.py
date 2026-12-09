import sys,numpy as np
sys.argv=['x',sys.argv[1],'3']
src=open('close3.py').read().split("print('vars'")[0]
exec(src)
# N: nullspace basis columns; residual width-2/3 vars; find linear relations among small vars
small=[k for k in var if (max(st for st,_ in k)+1)<=3]
f=lambda k:''.join(dict(k).get(i,'I') for i in range(max(st for st,_ in k)+1))
S=np.array([N[var[k]] for k in small])  # each var as vector in free params
# relations: left null space of S
u,sv,vh=np.linalg.svd(S.T);r=(sv>1e-9).sum()
rel=vh[r:]  # combos sum c_k * var_k = 0
for row in rel:
    nz=[(f(k),round(complex(c).real,3)) for k,c in zip(small,row/ row[np.argmax(abs(row))]) if abs(c)>1e-6]
    if len(nz)<=4:print(nz)
import itertools
names=[f(k) for k in small];rk=lambda idx:np.linalg.matrix_rank(S[idx],1e-8)
nz=[i for i in range(len(small)) if np.linalg.norm(S[i])>1e-8]
pairs=[(names[i],names[j]) for i,j in itertools.combinations(nz,2) if rk([i,j])<2]
print('proportional pairs:',pairs)
import math
h=float(sys.argv[1]) if False else 1.1
for a,b in [('YIY','ZIZ'),('XXY','ZXX'),('ZYY','ZZY'),('ZYX','XZY'),('XXZ','YXX'),('YZZ','YYZ'),('YZX','XYZ'),('YYY','ZZZ')]:
    i,j=names.index(a),names.index(b);ra=S[i];rb=S[j];k=np.argmax(abs(rb))
    print(a,'=',round((ra[k]/rb[k]).real,4),'*',b)
