"""Full-text cue screen, not eligibility assessment. Inputs: private licensed files and D01/D03/D36."""
import argparse,re,csv,io,hashlib,unicodedata as ud
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
from lxml import etree as E
import fitz
def clean(x):
 return re.sub(r'[\t \r]+',' ',ud.normalize('NFKC',x).replace('\xad','').replace('−','-')).strip()
def parts(b,typ):
 if typ=='PDF':
  with fitz.open(stream=b, filetype='pdf')as doc:
   return [(f'p{j+1}',clean(p.get_text()))for j,p in enumerate(doc)]
 if typ=='XML':
  tree=E.fromstring(b,parser=E.XMLParser(no_network=True,resolve_entities=False,recover=True,huge_tree=True))
  body=tree.find(".//{*}body")
  if body is None:body=tree
  ret=[('tbl'+str(i+1),clean(' '.join(x.itertext()))) for i,x in enumerate(body.iter('{*}table-wrap'))]
  text=clean(' '.join(body.itertext()))
 else:ret=[];text=clean(b.decode('utf-8-sig',errors='replace'))
 return ret+[(f'char{i+1}',text[i:i+3500])for i in range(0,len(text),2700)]
ab=re.compile(r'\bablat\w*|\bw\s*/\s*o\b|without (?:the |any )?(?:\w+[ -]){0,3}(?:module|component|attention|branch|block)|factorial|with and without',re.I)
acc=re.compile(r'\b(?:acc|accuracy|accuracies)\b',re.I)
tem=re.compile(r'tempor\w*|\bdynamic\w*|\bdFC\b|\bwindow\w*|\b(?:LSTM|GRU|RNN)\b|\btime[- ]?(?:series|varying|point|step)',re.I)
num=re.compile(r'(?<![\d.])(?:[1-9]\d\.\d{1,4}|0?\.\d{2,4})(?!\d)')
toggle=re.compile(r'[✓✔√✗✘☑☒×]|(?<!\w)(?:w/o|w/|off|on|yes|no)(?!\w)|(?<![0-9a-zA-Z.])[+\-](?![0-9a-zA-Z.])',re.I)
def screen(library,datafile,out,cache=None):
 index={r['screen_id']:r for r in csv.DictReader((library/'Source_library_index.csv').open(encoding='utf-8-sig')) if r['screen_id']}
 with ZipFile(datafile)as z:
  def read(n):
   return list(csv.DictReader(io.StringIO(z.read(next(k for k in z.namelist()if f'/D{n:02d}_'in k)).decode('utf-8-sig'))))
  ids={x['screen_id']for x in read(1) if x['eligible']=='1'}
  inv={x['screen_id']for x in read(3) if x['in_inventory']=='1'}
  d36={x['screen_id']for x in read(36)}
 assert (len(ids),len(inv),len(d36))==(488,260,12) and ids<=set(index)
 files={a:ZipFile(library/a) for a in {index[i]['volume']for i in ids}}
 rows=[]
 if cache:cache.mkdir(parents=True,exist_ok=True)
 for j,i in enumerate(sorted(ids)):
  a=index[i];raw=files[a['volume']].read(a['member'])
  assert hashlib.sha256(raw).hexdigest()==a['sha256']
  blocks=parts(raw,a['type'])
  if cache:(cache/(i+'.txt')).write_text('\n'.join('@@'+k+'\n'+t for k,t in blocks),encoding='utf8')
  temp=any(tem.search(t)for _,t in blocks)
  flag=any(ab.search(t)for _,t in blocks)
  cues=[k for k,t in blocks if acc.search(t)and len(set(num.findall(t)))>=4 and (ab.search(t) or len(toggle.findall(t))>=4)]
  paired=[k for k,t in blocks if k in cues and len(toggle.findall(t))>=8 and (re.search('[✓✔√✗✘☑☒]',t)or len(re.findall(r'\bw/o\b',t,re.I))>=3 or re.search(r'(?:\b(?:on|off|yes|no)\s*){4}',t,re.I))]
  # Second pass also retrieves table captions when numeric cells are images.
  cap=re.compile(r'\btabl?e?\.?\s*(?:[0-9]{1,2}|[ivx]{1,5})\b.{0,110}\b(?:ablat\w*|combinations?|components?|variants?|alternatives?|modules?|without)\b',re.I|re.S)
  sym=re.compile(r'[✓✔√✗✘☑☒]|\bw/o\b|\b(?:off|on|yes|no)\b(?=\s+(?:on|off|yes|no)\b)',re.I)
  tables=[k for k,t in blocks if cap.search(t)]
  marks=[k for k,t in blocks if len(sym.findall(t))>=4 and (acc.search(t)or ab.search(t))]
  accuracy=any(acc.search(t)for _,t in blocks)
  screen2=temp and accuracy and bool(tables or marks)
  rows.append(dict(screen_id=i,accuracy_cue=int(accuracy),table_cues='|'.join(tables),factor_cues='|'.join(marks),table_screen=int(screen2),source_type=a['type'],contributed=int(i in inv),original_D36=int(i in d36),source_sha256=a['sha256'],text_chars=sum(len(t)for _,t in blocks),temporal_cue=int(temp),ablation_cue=int(flag),candidate=int(temp and bool(cues)),locators='|'.join(cues),priority=int(temp and bool(paired)),priority_locators='|'.join(paired)))
  if j%100==0:print(j,flush=True)
 for f in files.values():f.close()
 with out.open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 print('n, contributing, D36, screen, priority',len(rows),Counter((r['contributed'],r['original_D36'],r['candidate'],r['priority'])for r in rows))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('library',type=Path);ap.add_argument('datafile',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--cache',type=Path)
 a=ap.parse_args();screen(a.library,a.datafile,a.out,a.cache)
