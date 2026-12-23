"""Run in a private working directory. Output includes individual predictions and must stay local."""
from pathlib import Path
import argparse, subprocess, sys
t=Path(__file__).resolve().parent
A=t/'models'/'temporal'
B=A.parent/'masking'
ap=argparse.ArgumentParser()
ap.add_argument('--download',action='store_true',help='fetch public PCP inputs. Otherwise use local abide_pcp')
ap.add_argument('--extra',action='store_true',help='run the extra window and attribution checks as well')
args=ap.parse_args()
def execute(f):
 print('Running',f.name,flush=True)
 subprocess.run([sys.executable,'-B','-u',str(f)],cwd=t,check=True)
(t/'materials').mkdir(exist_ok=True)
if args.download: execute(A/'fetch_abide_aal.py')
if not (A/'abide_pcp'/'Phenotypic_V1_0b_preprocessed1.csv').is_file():
 raise SystemExit('Place the preprocessed ABIDE inputs in '+str(A/'abide_pcp')+' or use --download.')
execute(A/'run_adjacency_comparison.py')
execute(t/'permutation_control.py')
execute(B/'run_abide_roi_masking.py')
execute(B/'run_abide_mask_sensitivity.py')
if args.extra:
 execute(t/'collect_masking_checks.py')
 for f in ['sensitivity_order_checked.py','sensitivity_roi.py','abide_robust.py']:execute(t/f)
print('Complete. Do not redistribute this working directory.')

