import re,unicodedata
from collections import defaultdict
rules={
 'RQ1':(r'\b(atlas(?:es)?|parcellation|sparsity|threshold(?:s|ing)?|adjacency (?:matrix|matrices)|connectivity measures?|edges?|brain network construction)\b',r'\b(AAL\d*|cc[- ]?(?:200|400)|HO|Dosenbach|Craddock|Schaefer|Pearson|different|varying|thresholds|sparsity|ablation|sensitivity|comparison|various|effect)\b'),
 'RQ2':(r'\b(temporal|dynamic|windows?|time[- ]varying|time series|temporal attention)\b',r'\b(static|shuffl\w*|permut\w*|reorder\w*|without|ablation|removing|w/o|baseline|versus)\b'),
 'RQ3':(r'\b(functional connectivity|rs[- ]?fMRI|fMRI|functional (?:MRI|network|modality)|FC)\b',r'\b(structural (?:MRI|connectivity|network|modality)|DTI|DWI|sMRI|dMRI|T1w?|diffusion MRI|SC)\b'),
 'RQ4':(r'\b(explain\w*|importance|salien\w*|explanations?|attribution\w*|biomarkers?|top[- ]\d+|key (?:brain )?(?:regions|rois)|interpretability|important (?:regions|rois))\b',r'\b(stab\w+|reproduc\w*|perturb\w*|masking|repeat\w*|remov\w*|delet\w*|occlusion|overlap|correlat\w*|dice|Jaccard|consisten\w*|frequenc\w*|random\w*|across (?:sites|folds))\b')}
patt={k:[re.compile(s,re.I)for s in v]for k,v in rules.items()}
support=[re.compile(t,re.I)for t in [r'\b(?:ablation|sensitivit[y]|different|versus|compared|comparison|effect of|without|influence of|w/o|consistency|importance of)\b',r'\b(?:Acc(?:uracy)?|dice|Jaccard|AUC|overlap|correlation|permutation|preservation)\b',r'\b(?:table|fig\.?|figure)\s*[s]?[0-9IVX]',r'(?<!\d)\d{1,2}(?:\.\d{1,4}| ?%)']]
def normal(txt):
 return ' '.join(unicodedata.normalize('NFKC',txt).replace('\x02','').replace('\xad','').split())
def scan(texts,query):
 a,b=patt[query];res=[]
 for number,page in enumerate(texts,1):
  v=normal(page)
  if number>1 and re.match(r'^(References|Bibliography|Literature cited)\b',v,re.I):break
  selected=None;seen=-1
  for m in a.finditer(v):
   if m.start()<=seen:continue
   start=max(0,m.start()-420);stop=m.end()+420
   z=b.search(v,start,stop)
   if not z:continue
   if z.start()==m.start():z=b.search(v,m.end(),stop)
   if not z:continue
   cut=v[start:stop]
   flags=[int(bool(p.search(cut))) for p in support]
   strength=sum(flags)
   rec=(strength,number,m.start(),m.group(),z.group(),''.join(map(str,flags)))
   if selected is None or strength>selected[0]:selected=rec
   seen=m.start()+65
   if strength==4:break
  if selected:res.append(selected)
 return sorted(res,key=lambda r:(-r[0],r[1],r[2]))
