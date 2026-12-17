import sys
layf=sys.argv[1]; codes=sys.argv[2].split(','); Ls=[int(x) for x in sys.argv[3].split(',')]
lines=open(layf).read().split('\n')
D=int(lines[0].split()[1]); layers=[]
for l in lines[1:1+D]:
    bits,s0,s1=l.split(); A=[[int(bits[4*i+j]) for j in range(4)] for i in range(4)]; layers.append((A,int(s0),int(s1)))
J={l.split()[1]:int(l.split()[2]) for l in lines if l.startswith('J ')}
pc=lambda x:bin(x).count('1')
# 4-bit cell Paulis b=(x0,x1,z0,z1) bits0..3 ; qubit q in {0,1}: x bit q, z bit q+2
def herm_mul(a,b):  # cell-level: product h(a)h(b) = i^k h(a^b); per qubit
    k=0
    for q in range(2):
        x1,z1=(a>>q)&1,(a>>(q+2))&1; x2,z2=(b>>q)&1,(b>>(q+2))&1
        P1=(x1,z1);P2=(x2,z2)
        tab={((1,0),(1,1)):1,((1,1),(0,1)):1,((0,1),(1,0)):1,((1,1),(1,0)):3,((0,1),(1,1)):3,((1,0),(0,1)):3}
        k+=tab.get((P1,P2),0)
    return k%4
def gate_table(A):
    img=lambda b: sum(((sum(A[i][j]*((b>>j)&1) for j in range(4))%2)<<i) for i in range(4))
    tbl=[]
    for b in range(16):
        # h(b) = i^{-k} prod h(e_i) ordered ; image prod h(A e_i) = i^{k'} h(Ab)
        acc=0;k=0;accI=0;kI=0
        for i in range(4):
            if (b>>i)&1:
                k+=herm_mul(acc,1<<i);acc^=1<<i
                e=img(1<<i);kI+=herm_mul(accI,e);accI^=e
        ph=(kI-k)%4
        assert ph in (0,2),ph
        tbl.append((img(b),1 if ph==0 else -1))
    return tbl
tables=[gate_table(A) for A,_,_ in layers]
# full Pauli on ring: list of L cell nibbles + sign
def apply(cells,sign,L):
    for li,(A,s0,s1) in enumerate(layers):
        tb=tables[li];new=[0]*L
        for c in range(L):
            b=cells[c]
            if b: im,sg=tb[b]; new[c]=im; sign*=sg
        # shift species: species0 comps bits 0,2 ; species1 bits 1,3
        sh=[0]*L
        for c in range(L):
            b=new[c]
            if b&5: sh[(c+s0)%L]|=b&5
            if b&10: sh[(c+s1)%L]|=b&10
        cells=sh
    return cells,sign
def to_int(cells):  # pack x bits and z bits
    x=z=0
    for c,b in enumerate(cells):
        x|=((b&1)|((b>>1&1)<<1))<<(2*c); z|=(((b>>2)&1)|(((b>>3)&1)<<1))<<(2*c)
    return x,z
def pmul(P,Q):  # Hermitian Paulis (x,z,s): returns product phase k and result
    x1,z1,s1=P;x2,z2,s2=Q
    Xa=x1&~z1;Ya=x1&z1;Za=~x1&z1;Xb=x2&~z2;Yb=x2&z2;Zb=~x2&z2
    n1=pc(Xa&Yb)+pc(Ya&Zb)+pc(Za&Xb);n3=pc(Ya&Xb)+pc(Za&Yb)+pc(Xa&Zb)
    k=(n1+3*n3)%4
    return k,(x1^x2,z1^z2,s1*s2)
def commute(P,Q): return (pc(P[0]&Q[1])+pc(P[1]&Q[0]))%2==0
for code in codes:
    cv=int(code,16);p=2**J[code]
    for L in Ls:
        if L%p: continue
        cells=[0]*L;w=0
        while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
        P0=(*to_int(cells),1);Q=[];cur,sg=cells,1;T=None
        for t in range(1,20001):
            x,z=to_int(cur);Q.append((x,z,sg))
            cur,sg=apply(cur,sg,L)
            if to_int(cur)==to_int(cells):
                T=t;final_sign=sg;break
        if T is None: print(code,L,"period > 20000");continue
        res=[]
        for pp in sorted({d for d in range(p,T+1,p) if T%d==0}):
            gens=[Q[m] for m in range(0,T,pp)]
            basis={}
            def reduce(Pq):
                x,z,s=Pq;ph=0
                while x or z:
                    v=(z<<(2*L))|x;piv=v.bit_length()-1
                    if piv not in basis: return (x,z,s,ph),piv
                    k,(x,z,s)=pmul((x,z,s),basis[piv]);ph=(ph+k)%4
                return (x,z,s,ph),None
            negI=False
            for g in gens:
                (x,z,s,ph),piv=reduce(g)
                if piv is None:
                    if s*(1 if ph==0 else -1)==-1 or ph%2: negI=True
                else: basis[piv]=(x,z,s*(1 if ph==0 else -1))
            if negI: res.append(f"p'={pp}:-I"); continue
            E=0
            for t in range(T):
                (x,z,s,ph),piv=reduce(Q[t])
                if piv is None: E+=s*(1 if ph==0 else -1)
            res.append(f"p'={pp}:E={E}/{T}")
        print(code,"L=",L,"T=",T," ".join(res))
        continue
        print(f"{code} (p={p}) L={L} cells: period T={T} (returns with sign {final_sign:+d}), G abelian={iso}, -I in G={negI}, witness E={E}/{T}={E/T:.4f}")
