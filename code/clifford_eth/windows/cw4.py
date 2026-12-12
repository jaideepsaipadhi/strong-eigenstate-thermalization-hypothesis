src=open('/tmp/cl/cw.py').read().split("dims,dC,r=core_and_r")[0]
exec(src)
import pickle
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
M4=[[frozenset(M[r][c]) for c in range(4)] for r in range(4)]
for A,B in [(12,4),(16,4),(20,4)]:
    dims,dC,r=core_and_r(Dt_of(M4),A=A,B=B)
    print("box",A,B,"Lambda image dims",dims,"core dim",dC,"r",r,"=> CW bound k* <=",r+1,flush=True)
dims,dC,r=core_and_r(Dt_of(MM))
print("sanity VaVb:",dims,dC,r)
