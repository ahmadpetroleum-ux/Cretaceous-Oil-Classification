import sys
from pathlib import Path
from docx import Document
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parent

def extract(path):
 t=Document(path).tables
 ids=[f'S{i}' for i in range(1,25)]
 a=t[2].rows
 b=np.array([[float(c.text) for c in r.cells[1:]] for r in list(a[2:17])+list(a[20:35])]).reshape(2,15,12).transpose(1,0,2).reshape(15,24).T
 hrows=[r for j in (0,1) for r in t[j].rows[1:]]
 h=np.array([[float(c.text) for c in r.cells[2:]] for r in hrows]).T
 assert b.shape==(24,15) and h.shape==(24,87) and (h>0).all()
 for name,x,cols in [('biomarkers',b,[r.cells[0].text for r in a[2:17]]),('hrgc_raw',h,[r.cells[0].text for r in hrows])]:
  pd.DataFrame(x,index=ids,columns=cols).to_csv(ROOT/'data'/f'{name}.csv',index_label='sample')
 for j in range(3,8):
  pd.DataFrame([[c.text for c in r.cells] for r in t[j].rows]).to_csv(ROOT/'data'/f'reported_table_{j}.csv',index=False,header=False)
if __name__=='__main__': extract(sys.argv[1])
