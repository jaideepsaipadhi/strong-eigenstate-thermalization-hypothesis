exec(open('/tmp/z.py').read().split("Fm=np.array(F)")[0])
def P(R,n):
    M=np.eye(k,dtype=np.uint8)
    for _ in range(n): M=(M@R)%2
    return M
N=12
fams={
 "T1^a T0^b": [ (lam@P(R1,a)@P(R0,b))%2 for a in range(N) for b in range(N)],
 "T0^b T1^a": [ (lam@P(R0,b)@P(R1,a))%2 for a in range(N) for b in range(N)],
 "T1^a":      [ (lam@P(R1,a))%2 for a in range(N)],
 "T0^b T1^a T0^c":[ (lam@P(R0,b)@P(R1,a)@P(R0,c))%2 for a in range(N) for b in range(6) for c in range(6)],
}
for nm,L_ in fams.items(): print(nm, np.linalg.matrix_rank(G2(np.array(L_))), "of", len(F))
