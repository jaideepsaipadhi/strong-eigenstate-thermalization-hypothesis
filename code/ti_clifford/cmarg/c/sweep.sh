for dA in 12 16 20 24 30 36 44 52 60; do
 for seed in 1 2; do
  python3 -I -c "
import random,sys; random.seed($dA*10+$seed); dA=$dA
A=sorted({0,2*dA}|{2*i for i in range(1,dA) if random.random()<0.3}); open('sw.txt','w').write(repr(A))"
  python3 -I dump.py sw.txt swmat.txt >/dev/null
  echo -n "degA=$dA seed=$seed: "; timeout 60 /tmp/cc/cert3 swmat.txt 12 6 | tail -1
 done
done
