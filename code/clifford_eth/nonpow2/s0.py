from per import mul,mm
import math
def rank(rows):
    r=0;rows=list(rows)
    for bit in range(max(x.bit_length() for x in rows) if rows else 0):
        piv=None
        for i in range(r,len(rows)):
            if rows[i]>>bit&1: piv=i;break
        if piv is None: continue
        rows[r],rows[piv]=rows[piv],rows[r]
        for i in range(len(rows)):
            if i!=r and rows[i]>>bit&1: rows[i]^=rows[r]
        r+=1
    return r
def F2mat(P,q):  # 2q x 2q matrix rows as ints, of P - I
    rows=[]
    for j in range(2):
        for s in range(q):
            e=1<<s
            # column vector e in slot j: image = P[:,j]*e
            v0=mul(P[0][j],e,q); v1=mul(P[1][j],e,q)
            if j==0: v0^=e
            else: v1^=e
            rows.append(v0|(v1<<q))
    return rows
for q in [5,7,9,11,13,15,17,19,21,23]:
    a=(1|2|(1<<(q-1)));M=[[0,1],[1,a]];I=[[1,0],[0,1]];P=M;S=0;t=1;cs={}
    while P!=I:
        c=rank(F2mat(P,q));cs[c]=cs.get(c,0)+1;S+=2**(-c/2);P=mm(P,M,q);t+=1
    print(q,t,round(S,4),sorted(cs.items())[:4])
