exec(open('fw.py').read().split("base=subprocess")[0].replace("hmax=max(h.values());print","return I,idx,h,C,g,rank\n    print"))
import subprocess
def mm(A,B):
    out=[]
    for r in A:
        acc=0;j=0
        while r:
            if r&1: acc^=B[j]
            r>>=1;j+=1
        out.append(acc)
    return out
base=subprocess.run(['./layers','8','101','0'],capture_output=True,text=True).stdout.split('\n')
D=int(base[0].split()[1]);L0=[l.split() for l in base[1:1+D]]
for k in [2,3]:
    lines=[f"{b} {int(s0)*2**j} {int(s1)*2**j}" for j in range(k) for b,s0,s1 in L0]
    open('/tmp/fl.txt','w').write(f"D {len(lines)}\n"+"\n".join(lines)+"\n")
    I,idx,h,C,g,rank=analyze(chi_monos(loadM('/tmp/fl.txt')),"")
    P=C[:]
    for _ in range(8): P=mm(P,P)
    prof=[rank([P[idx[u]] for u in I if h[u]>=N]) for N in range(max(h.values())+1)]
    exact=[rank([P[idx[u]] for u in I if h[u]==N]) for N in range(max(h.values())+1)]
    print("k",k,"g",g,"stable rank",rank(P),"\n rank pi(A_N):",prof,"\n rank pi(layer N):",exact)
