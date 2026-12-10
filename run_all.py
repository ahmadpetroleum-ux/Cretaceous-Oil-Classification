"""Run checks or regenerate results in a separate working copy."""
import argparse, os, shutil, subprocess, sys
from pathlib import Path
R=Path(__file__).resolve().parent

def main():
 p=argparse.ArgumentParser(description=__doc__); p.add_argument('--mode',choices=['check','refresh','refit','final-outputs'],default='check'); p.add_argument('--work-dir',type=Path); p.add_argument('--workers',type=int,default=4); a=p.parse_args()
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',MPLBACKEND='Agg')
 def run(root,*args):subprocess.run([sys.executable,*args],cwd=root,env=env,check=True)
 run(R,'tests/check_artifacts.py')
 if a.mode=='check':return
 if a.mode=='final-outputs':
  for script in ['src/validation/prepare_final_figures.py','src/validation/export_final_tables.py','src/plotting/plot_figure7_final.py','src/plotting/plot_figure11_final.py','src/plotting/plot_figure12_final.py']:run(R,script)
  return
 W=(a.work_dir or R/'work'/a.mode).resolve()
 if W.exists():p.error('work directory already exists; choose a new directory')
 W.mkdir(parents=True)
 for group in ('core','validation','plotting'):
  for f in (R/'src'/group).glob('*.py'):shutil.copy2(f,W/f.name)
 for d in ['data','tests']:shutil.copytree(R/d,W/d)
 if a.mode=='refresh':shutil.copytree(R/'results',W/'results')
 else:
  (W/'results').mkdir();run(W,'classical.py');run(W,'validate_loo.py');run(W,'verify_spectral_loo.py')
  import pandas as pd
  O=W/'results'; f=pd.read_csv(O/'primary_loo_verified.csv');f[f.input=='Integrated'].drop(columns='input').to_csv(O/'integrated_loo_verified.csv',index=False)
  f=pd.read_csv(O/'weight_loo_verified.csv');f.to_csv(O/'weight_grid_complete.csv',index=False);f.groupby(['weight','PC']).agg(K=('K','first'),BIC=('BIC','first'),mean_ARI=('ARI','mean'),min_ARI=('ARI','min'),n=('ARI','size')).to_csv(O/'weight_grid_summary.csv')
 run(W,'validate_bayesian.py','--all','--workers',str(a.workers))
 for script in ['parameters.py','audit_pca.py','audit_posterior.py','audit_classical.py','audit_remaining_tables.py','plot_loo_verified.py','plot_spectral_verified.py','plot_verified_figures.py','plot_weight_grid.py','verify_consensus.py']:run(W,script)
 run(W,'tests/check_artifacts.py');print('Outputs:',W)
if __name__=='__main__':main()
