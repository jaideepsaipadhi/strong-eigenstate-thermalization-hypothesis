import pickle,sys
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
def cseq(pstr,W):
    OFF=8*W+64
    v=[0,0,0,0]
    for i,ch in enumerate(pstr):
        cell,q=divmod(i,2); b=1<<(OFF+cell)
        if ch in 'XY': v[q]^=b
        if ch in 'ZY': v[2+q]^=b
    w=list(v); out=[0]
    for t in range(1,W):
        nw=[0,0,0,0]
        for r in range(4):
            acc=0
            for cc in range(4):
                x=w[cc]
                if not x: continue
                for e in M[r][cc]:
                    acc^= (x<<e) if e>=0 else (x>>(-e))
            nw[r]=acc
        w=nw
        par=(bin(v[0]&w[2]).count('1')+bin(v[1]&w[3]).count('1')+bin(v[2]&w[0]).count('1')+bin(v[3]&w[1]).count('1'))&1
        out.append(par)
    return out
if __name__=="__main__":
    W=4096
    for p in ["XXZXIX","XIYYZY","YXIYYZ","XYZXY"]:
        c=cseq(p,W)
        best=(0,None)
        for c0 in range(1,200):
            S=[c0*2**j for j in range(30) if c0*2**j<W]
            ok=[S[0]]
            for s in S[1:]:
                if all(c[s-x] for x in ok): ok.append(s)
                else: break
            if len(ok)>best[0]: best=(len(ok),ok)
        print(p,"best 2-geometric clique",best,flush=True)
