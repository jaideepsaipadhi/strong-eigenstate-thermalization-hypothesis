exec(open('/tmp/fam.py').read().split("fams={")[0])
# basis vectors of E restricted to (0,h): find E-coords with first comp zero -> use T0^m0 image of all E (first comp becomes const)
import itertools
rows=[ (lam@P(R1,a)@P(R0,c))%2 for a in range(N) for c in range(20,20+N)]
print("rank of {lam T1^a T0^c}, c large:",np.linalg.matrix_rank(G2(np.array(rows))),"of",len(F))
img=P(R0,20)  # image of T0^20 ; its column space = states (const,*)
print("dim image T0^20:",np.linalg.matrix_rank(G2(img)))
