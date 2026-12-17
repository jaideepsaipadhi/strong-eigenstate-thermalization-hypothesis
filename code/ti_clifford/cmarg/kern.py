import sys
exec(open('tableau.py').read().split("for code in codes:")[0])
def pgcd(a,b):
    while b:
        while a and a.bit_length()>=b.bit_length(): a^=b<<(a.bit_length()-b.bit_length())
        a,b=b,a
    return a
def pmulp(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
    return r
def fac(f):  # factor over F2 by trial with small irreducibles
    out=[];d=2
    while f>1 and d<1<<12:
        if pgcd(f,d)==d and d!=1:
            # check d irreducible: no smaller factor found before
            c=0
            while True:
                q=0;r=f
                # divide
                qq=0;rr=f
                while rr and rr.bit_length()>=d.bit_length():
                    s=rr.bit_length()-d.bit_length();qq|=1<<s;rr^=d<<s
                if rr: break
                f=qq;c+=1
            out.append((bin(d)[2:],c))
        d+=1
    return out
for code in codes:
  for L in Ls:
    cv=int(code,16);cells=[0]*L;w=0
    while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
    Q=[];cur,sg=cells,1
    for t in range(1,200001):
        x,z=to_int(cur);Q.append((x,z,sg));cur,sg=apply(cur,sg,L)
        if to_int(cur)==to_int(cells): T=t;break
    for pp in [d for d in range(1,T+1) if T%d==0 and d<=200]:
        N=T//pp;gens=[Q[m*pp] for m in range(N)]
        if not all(commute(a,b) for i,a in enumerate(gens) for b in gens[i+1:]): continue
        # nullspace: elimination tracking combos
        rows=[];null=[]
        for m,g in enumerate(gens):
            v=(g[1]<<(2*L))|g[0];c=1<<m
            for (rv,rc) in rows:
                if v^rv<v: v^=rv;c^=rc
            if v: rows.append((v,c));rows.sort(key=lambda r:-r[0])
            else: null.append(c)
        mu=0
        for c in null: mu=pgcd(mu,c) if mu else c
        mu=pgcd(mu,(1<<N)|1)
        # sign of mu combo
        acc=(0,0,1);ph=0
        for m in range(N):
            if (mu>>m)&1: k,acc=pmul(acc,gens[m]);ph=(ph+k)%4
        s=acc[2]*(1 if ph==0 else -1)
        print(code,L,"T",T,"p'",pp,"N",N,"mu=",fac(mu),"sign(mu)=",s)
