import galois,numpy as np,itertools,sys
GF2=galois.GF(2)
for k in (7,8,9,10):
    F=galois.GF(2**k); M=2**k-1
    seen=set(); cos=[]
    for d in range(1,M+1):
        if d%M in seen or d==M: continue
        c=sorted({(d*2**l)%M for l in range(k)}); seen|=set(c); cos.append(c)
    cos.append([0])  # exponent 0 -> element 1 (alpha^0)
    a=F.primitive_element
    els=[ [a**e for e in c] for c in cos]
    sizes=np.array([len(c) for c in cos])
    def colbits(j):  # for each coset, sum x^j as k-bit vector
        return np.array([[ (int(sum((x**j for x in cs),F(0)))>>b)&1 for b in range(k)] for cs in els]).T  # k x ncos
    found=[]
    for n in range(6,min(2**k-1,4*2**(k//2)+40),2):
        rows=[];rhs=[]
        for j in list(range(1,n-3,2)):
            B=colbits(j); rows+=list(B); rhs+=[0]*k
        B=colbits(n-3); rows+=list(B); rhs+=[1]+[0]*(k-1)
        B=colbits(M-1); rows+=list(B); rhs+=[0]*k
        A=GF2(np.array(rows)%2); bvec=GF2(np.array(rhs))
        aug=np.hstack([A,bvec.reshape(-1,1)])
        R=aug.row_reduce(); R=np.array(R)
        ncol=A.shape[1]
        if any(R[i,:ncol].sum()==0 and R[i,ncol]==1 for i in range(R.shape[0])): continue
        # particular + nullspace
        piv=[];
        for i in range(R.shape[0]):
            nz=np.nonzero(R[i,:ncol])[0]
            if len(nz): piv.append((i,nz[0]))
        x0=np.zeros(ncol,dtype=int)
        for i,c in piv: x0[c]=R[i,ncol]
        N=A.null_space(); N=np.array(N)
        if N.shape[0]>18: print(" k",k,"n",n,"nullity",N.shape[0],"(skip enum)"); continue
        for coef in itertools.product((0,1),repeat=N.shape[0]):
            x=(x0+ (np.array(coef)@N if N.shape[0] else 0))%2
            if int(sizes@x)==n: found.append(n); break
    print("k",k,"split-member degrees found:",sorted(set(found)),flush=True)
