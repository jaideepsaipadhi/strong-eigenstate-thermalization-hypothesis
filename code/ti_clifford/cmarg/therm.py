src=open('pumpsp2.py').read().split("# functionals for many m")[0]
import sys
AA,BB,WW=sys.argv[1],sys.argv[2],sys.argv[3]
sys.argv=['x',AA,BB,WW];exec(src)
exec(open('as13.py').read().split("print(\"deg tau\"")[0].replace("AA,BB,WM=sys.argv[1],sys.argv[2],int(sys.argv[3])","AA,BB,WM=AA,BB,1"))
cache={}
def c(v,m):
    if m not in cache: cache[m]=Tpair(m)
    return cv(v[0],v[1],*cache[m])
def thermal(v):
    for L in range(1,21):
        for s in range(0,4):
            for A in range(1,17):
                t=[A<<(j*L+s) for j in range(4)]
                if all(c(v,t[j]-t[i]) for i in range(4) for j in range(i+1,4)): return (L,s,A)
    return None
res=[(v,thermal(v),chain(v[0],v[1])) for v in strings]
print("strings",len(res),"| certified thermal",sum(1 for r in res if r[1]),"| formula chains",sum(1 for r in res if r[2]),
 "| chains certified thermal (contradiction)",sum(1 for r in res if r[1] and r[2]),"| non-chains not certified",sum(1 for r in res if not r[1] and not r[2]))
