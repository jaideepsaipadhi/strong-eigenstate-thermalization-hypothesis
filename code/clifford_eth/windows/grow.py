from fastc import cseq
from gclq import greedy
import random; random.seed(3)
for p in ['YIZXIX','YXXZYX','YYXXIZ']:
    c=cseq(p,4096); print(p,[(W,greedy(c,W,40)) for W in [512,2048,4096]],flush=True)
