from pathlib import Path
from shutil import copyfile
t=Path(__file__).resolve().parent
B=t/'models'/'masking'
for key,target in [('Mask_Sensitivity','Data_S8_RQ4_mask_comparison.csv'),('Jaccard_Null','Data_S16_map_overlap.csv')]:
 copyfile(B/('ABIDE_RQ4_'+key+'_2026-12-10.csv'),t/'materials'/target)

