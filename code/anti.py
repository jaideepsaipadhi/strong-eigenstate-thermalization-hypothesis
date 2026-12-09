exec(open('pstep.py').read().split("A={((0,'Z'),):1}")[0])
A={((0,'Z'),):1}
for d in range(1,5):
    A=step(A)
    res=[]
    for r in range(-d-1,d+2):
        sg=set(1 if dict(k).get(r,'I') in 'IZ' else -1 for k in A)
        if sg=={-1}: res.append(r)
    print('t=%d: Z_0(t) exactly anticommutes with Z_r for r in'%d,res,flush=True)
