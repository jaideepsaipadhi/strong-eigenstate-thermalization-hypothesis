import sys
# block diag: species0 (comps 0,2) M_{a,b}, species1 (comps 1,3) M_{a2,b2}; M=[[a,ab+1],[1,b]] on (x,z)
def L(s): return set(map(int,s.split(','))) if s else set()
def lp(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
a,b,a2,b2=[L(x) for x in sys.argv[1:5]]
out=[]
for (A,B,cx,cz) in ((a,b,0,2),(a2,b2,1,3)):
    E={(cx,cx):A,(cx,cz):lp(A,B)^{0},(cz,cx):{0},(cz,cz):B}
    for (i,j),S in E.items():
        if S: out.append(f"{i} {j} {len(S)} "+" ".join(map(str,sorted(S))))
open(sys.argv[5],'w').write("\n".join(out)+"\n")
