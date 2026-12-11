exec(open('/tmp/cl/kern.py').read().split("K,Dc=kernel(MM)")[0])
def berlekamp(s):
  # GF(2) Berlekamp-Massey: returns linear complexity
  n=len(s);C=[1]+[0]*n;B=[1]+[0]*n;L=0;m=1
  for i in range(n):
    d=s[i]
    for j in range(1,L+1): d^=C[j]&s[i-j]
    if d==0: m+=1;continue
    T=C[:]
    for j in range(m,n+1): C[j]^=B[j-m]
    if 2*L<=i: L=i+1-L;B=T;m=1
    else: m+=1
  return L
def hseries(MM,Nt=600):
  f=series_inv(Dt_of(MM),Nt);return {k:[1 if k in f[n] else 0 for n in range(Nt)] for k in range(-5,6)}
H=hseries(MM)
print('VaVb linear complexity of h_k over 600 terms (rational iff << 300):',{k:berlekamp(H[k]) for k in H})
import random
random.seed(2)
for t in range(5):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  H2=hseries(M2);print('random',t,{k:berlekamp(H2[k]) for k in H2})
