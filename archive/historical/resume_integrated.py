from validate_bayesian import chain,summarize
from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as p:list(p.map(chain,[('Integrated',3,c,j) for c in [1,2] for j in range(4)]))
 summarize()
