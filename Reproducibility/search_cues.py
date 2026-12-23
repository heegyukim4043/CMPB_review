"""Term-pair locator used for D28. A hit is not a decision."""
import re
cue={
'RQ1':[r'\b(atlas(?:es)?|parcellation|sparsity|threshold(?:s|ing)?|adjacency|edge definition|connectivity estimation)\b',r'\b(AAL\d*|HO|cc[- ]?200|Dosenbach|Craddock|Schaefer|Pearson|different|varying|sensitivity)\b'],
'RQ2':[r'\b(temporal|dynamic|window(?:s|ing)?|time[- ]varying)\b',r'\b(static|shuffl\w*|permut\w*|reorder\w*|without|ablation|removing)\b'],
'RQ3':[r'\b(fMRI|rs[- ]?fMRI|functional connectivity)\b',r'\b(sMRI|dMRI|DTI|DWI|T1w?|structural connectivity|structural MRI|diffusion MRI)\b'],
'RQ4':[r'\b(importance|salient|explanation\w*|attributions?|selected regions|saliency|important (?:regions|ROIs)|interpretability)\b',r'\b(stability|reproducib\w*|perturb\w*|masking|repeat\w*|occlusion|overlap|correlat\w*|Jaccard|consisten\w*)\b']}
flags={k:[re.compile(v,re.I)for v in pattern] for k,pattern in cue.items()}

def scan(rq,doc):
 aa,bb=flags[rq];hits=[];hx,fmt,pgs=doc
 for page,unit in enumerate(pgs,1):
  unit=' '.join(unit.split())
  if len(unit)<24:continue
  if re.match(r'^(references|bibliography)\b',unit,re.I):break
  for m in aa.finditer(unit):
   l=max(0,m.start()-500);end=m.end()+500
   n=bb.search(unit,l,end)
   if not n:continue
   w=unit[l:end];quant=bool(re.search(r'(?:\d{1,3}\.\d+|\d{2,3}\s?%)',w))
   perf=bool(re.search(r'\b(?:accuracy|acc|auc|AUROC|F1|sensitivity|correlation|Jaccard|Dice|overlap|agreement)\b',w,re.I))
   lab=bool(re.search(r'(?:Table|Fig\.?)\s+[IV0-9]',w))
   hits.append((4*quant+2*perf+lab,page,fmt+' '+str(page),m.group().strip(),n.group().strip(),m.start()))
 if not hits:return ('0','','','','','')
 s0,pg,loc,u,v,offset=sorted(hits,key=lambda r:(-r[0],r[1],r[5]))[0]
 return str(len(set(z[1]for z in hits))),loc,u,v,str(s0),str(offset)
