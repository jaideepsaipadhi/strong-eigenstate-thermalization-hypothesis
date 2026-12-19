import sys,galois,math
sys.argv=['x'];exec(open('b0.py').read().split("for f,e in")[0])
M=loadM('/tmp/l101z.txt')
for L in [13,29,37,61,67]:
    irr=galois.Poly([1]*L,field=galois.GF(2))
    F=galois.GF(2**(L-1),irreducible_poly=irr,verify=False);q=2**(L-1);s=2**((L-1)//2);y=F(2);O=F(1)
    def ev(p):
        x,sh=p;val=F(0);i=0
        while x:
            if x&1: val+= y**((i-sh)%L)
            x>>=1;i+=1
        return val
    A=F([[ev(M[a][b]) for b in range(4)] for a in range(4)])
    roots=A.characteristic_poly().roots()
    tor=[r for r in roots if r**(s+1)==O]
    yi=y**(L-1)
    found=[]
    for r in tor:
        for code in range(1,1<<9):
            R=F(0);Ri=F(0)
            for k in range(9):
                if code>>k&1: R+=y**k; Ri+=yi**k
            if R==0 or Ri==0: continue
            for e in range(L):
                if r==(R/Ri)*y**e: found.append((bin(code),e));break
            if found and found[-1][0]==bin(code): break
    print("L",L,"torus eigenvalues:",len(tor),"matches R(z)/R(z^-1)*z^e with deg R<=8:",found[:4],flush=True)
