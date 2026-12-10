from validate_bayesian import chain,summarize
from concurrent.futures import ProcessPoolExecutor
import sys
if __name__=='__main__':
 c=float(sys.argv[1]); c=int(c) if c.is_integer() else c
 with ProcessPoolExecutor(max_workers=4) as p:list(p.map(chain,[('Biomarker',2,c,j) for j in range(4)]))
 summarize()
