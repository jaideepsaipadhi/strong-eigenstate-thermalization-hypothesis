import pickle
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
OFF=200
def vec(p):
    v=[0]*4
    for i,ch in enumerate(p):
        cell,q=divmod(i,2); b=1<<(OFF+cell)
        if ch in 'XY': v[q]^=b
        if ch in 'ZY': v[2+q]^=b
    return v
def step(w):
    return [ (lambda r: __import__('functools').reduce(lambda a,b:a^b,[((w[c]<<e) if e>=0 else (w[c]>>-e)) for c in range(4) for e in M[r][c]],0))(r) for r in range(4)]
a,b=vec('IXIYYZY'),vec('IYXIYYZ')
w=a
for n in range(40):
    for j in range(-20,21):
        if [ (x<<j if j>=0 else x>>-j) for x in w]==b: print('IYXIYYZ = y^%d M^%d (IXIYYZY)'%(j,n))
    w=step(w)
