"""Independent header-based cell audit against manuscript tables."""
from pathlib import Path
from decimal import Decimal
from docx import Document
import csv,sys,json
import pandas as pd
ROOT=Path(__file__).resolve().parent

def audit(path):
 t=Document(path).tables; expected={'biomarkers':{},'hrgc_raw':{}}; intervals={}
 for j in (0,1):
  rows=[[c.text.strip() for c in r.cells] for r in t[j].rows]; ids=rows[0][2:]
  for r in rows[1:]:
   intervals[r[0]]=r[1]
   for s,v in zip(ids,r[2:]):
    key=(s,r[0]); assert key not in expected['hrgc_raw'];expected['hrgc_raw'][key]=Decimal(v)
 rows=[[c.text.strip() for c in r.cells] for r in t[2].rows]; ids=[]
 for r in rows:
  if r[0]=='Biomarker index':ids=r[1:];continue
  if not ids or not all(x.startswith('S') and x[1:].isdigit() for x in ids):continue
  if r[0].startswith('Panel') or not r[0]:continue
  try: vals=[Decimal(v) for v in r[1:]]
  except Exception:continue
  for s,v in zip(ids,vals):
   key=(s,r[0]);assert key not in expected['biomarkers'];expected['biomarkers'][key]=v
 report={}; detail=[]
 for name,exp in expected.items():
  with open(ROOT/'data'/f'{name}.csv') as f:
   reader=csv.DictReader(f); actual={(r['sample'],k):Decimal(v) for r in reader for k,v in r.items() if k!='sample'}
  for key in sorted(exp.keys()|actual.keys()):
   a,b=exp.get(key),actual.get(key);detail.append([name,*key,str(a),str(b),a==b])
  report[name]={'source_cells':len(exp),'csv_cells':len(actual),'mismatches':sum(exp.get(k)!=actual.get(k) for k in exp.keys()|actual.keys()),'nonpositive':sum(v<=0 for v in actual.values()),'min':str(min(actual.values())),'max':str(max(actual.values()))}
 pd.DataFrame(detail,columns=['dataset','sample','variable','manuscript','csv','match']).to_csv(ROOT/'results/data_cell_audit.csv',index=False)
 pd.Series(intervals,name='n_alkane_interval').to_csv(ROOT/'data/hrgc_intervals.csv',index_label='ratio')
 (ROOT/'results/data_audit.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':audit(sys.argv[1])
