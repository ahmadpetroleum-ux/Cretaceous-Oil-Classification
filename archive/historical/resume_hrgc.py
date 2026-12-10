from validate_bayesian import chain,summarize
from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as p:list(p.map(chain,[('HRGC',3,2,j) for j in range(4)]))
 summarize()
