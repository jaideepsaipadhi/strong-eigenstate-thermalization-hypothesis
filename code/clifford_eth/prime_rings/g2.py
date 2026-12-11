import pickle,stim
from mpoly import full
M=pickle.load(open('M.pkl','rb'))
v=[{2,4,5,6},{0,1,2,3,4,5,6},{1,2,5,7},{0,1,3}]  # x0,x1,z0,z1 (rows order X0,X1,Z0,Z1)
out=[set() for _ in range(4)]
for i in range(4):
    for j in range(4):
        for a in M[i][j]:
            for b in v[j]: out[i]^={a+b}
print(out); print([ {e+1 for e in s} for s in v])
