import pickle
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
def run(pstr,N):
    OFF=8*N+64; v=[0]*4
    for i,ch in enumerate(pstr):
        cell,q=divmod(i,2); b=1<<(OFF+cell)
        if ch in 'XY': v[q]^=b
        if ch in 'ZY': v[2+q]^=b
    w=list(v); bad=[]
    for n in range(1,N):
        nw=[0]*4
        for r in range(4):
            acc=0
            for cc in range(4):
                x=w[cc]
                if x:
                    for e in M[r][cc]: acc^=(x<<e) if e>=0 else (x>>(-e))
            nw[r]=acc
        w=nw
        if n%4==0:
            for j in range(-12,13):  # cell shifts of v
                sh=lambda x:(x<<j) if j>=0 else (x>>-j)
                par=(bin(sh(v[0])&w[2]).count('1')+bin(sh(v[1])&w[3]).count('1')+bin(sh(v[2])&w[0]).count('1')+bin(sh(v[3])&w[1]).count('1'))&1
                if par: bad.append((n,j))
    return bad
for s in ('IXIYYZY','IYXIYYZ','IXXZXIX'):
    b=run(s,1024); print(s,'shift-anticommuting (n=4k,j):',len(b),b[:8])
