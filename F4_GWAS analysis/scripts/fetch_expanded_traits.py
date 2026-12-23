#!/usr/bin/env python3
"""Public GWAS releases. Python standard library only. Optional failures audited."""
import argparse, concurrent.futures, csv, hashlib, http.cookiejar, json, logging
import re, shutil, time, urllib.parse, urllib.request
from datetime import datetime, timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]/'outputs/gwas'
URLS={
 'catalog_associations.zip':'https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip',
 'catalog_metadata.json':'https://www.ebi.ac.uk/gwas/rest/api/v2/metadata',
 'efo.obo':'https://www.ebi.ac.uk/efo/efo.obo',
 'geneasso_traits.json':'https://www.geneasso.net/api/trait/page?pageSize=10000&pageNum=1',
 'geneasso_magma.txt':'https://www.geneasso.net/api/download/static/MAGMA.download.txt',
 'public_magma_metadata.csv':'https://raw.githubusercontent.com/neurogenomics/MAGMA_Files_Public/master/metadata.csv'}
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def fetch(url,p,refresh=False,opener=None,data=None,timeout=60):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);cached=p.is_file() and not refresh
 if not cached:
  for attempt in range(3):
   try:
    req=urllib.request.Request(url,data=data,headers={'User-Agent':'StableAgingGWAS/1.0'})
    with (opener.open(req,timeout=timeout) if opener else urllib.request.urlopen(req,timeout=timeout)) as r:
     with p.with_name(p.name+'.part').open('wb') as f:shutil.copyfileobj(r,f,1048576)
    p.with_name(p.name+'.part').replace(p);break
   except Exception:
    if attempt==2:raise
    time.sleep(1+attempt)
 return dict(file=str(p),url=url,sha256=digest(p),bytes=p.stat().st_size,reused_cache=cached,checked_utc=datetime.now(timezone.utc).isoformat(),status='OK')
def download(out=ROOT,refresh=False,try_atlas=True):
 out=Path(out).resolve();folder=out/'resources/expanded';folder.mkdir(parents=True,exist_ok=True);records=[]
 def get(item):
  name,url=item
  try:
   r=fetch(url,folder/name,refresh);logging.info('%s: %d bytes',name,r['bytes']);return r
  except Exception as e:
   logging.error('%s: %s',name,e)
   if not (folder/name).exists():raise
   return dict(file=str(folder/name),url=url,sha256=digest(folder/name),status='STALE_CACHE_AFTER_REFRESH_FAILURE',error=str(e))
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:records.extend(pool.map(get,URLS.items()))
 meta=json.loads((folder/'geneasso_traits.json').read_text())['data']
 if len(meta['records'])!=meta['total']:raise RuntimeError('GENEasso needs pagination')
 public=list(csv.DictReader((folder/'public_magma_metadata.csv').open()))
 def get_gene(row):
  url=row['genes_out_url'].replace('github.com/neurogenomics/MAGMA_Files_Public/raw/','raw.githubusercontent.com/neurogenomics/MAGMA_Files_Public/')
  try:return dict(dataset_id=row['id'],trait=row['trait'],**fetch(url,folder/'public_magma'/(row['id']+'.genes.out')))
  except Exception as e:return dict(dataset_id=row['id'],trait=row['trait'],url=url,status='FAILED',error=str(e))
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:records.extend(pool.map(get_gene,public))
 if try_atlas and not (folder/'gwasATLAS_v20191115_magma_P.txt.gz').exists():
  for host in ['https://atlas.ctglab.nl','https://fumatest.ctglab.nl','https://www.pvsge103.labs.vu.nl']:
   try:
    opener=urllib.request.build_opener(urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
    html=opener.open(host+'/',timeout=15).read().decode()
    match=re.search(r'name=[\"\']_token[\"\'][^>]*value=[\"\']([^\"\']+)',html)
    if not match:raise ValueError('Official CSRF token not found')
    for name in ['gwasATLAS_v20191115.txt.gz','gwasATLAS_v20191115_magma_P.txt.gz']:
     data=urllib.parse.urlencode({'_token':match.group(1),'file':name}).encode()
     records.append(fetch(host+'/home/release',folder/name,opener=opener,data=data,timeout=90))
    break
   except Exception as e:records.append(dict(url=host,status='UNAVAILABLE',error=str(e)))
 for r in records:
  if 'file' in r:r['file']=str(Path(r['file']).relative_to(out))
 (folder/'download_manifest.json').write_text(json.dumps(records,indent=2,ensure_ascii=False)+'\n')
 logging.info('Public full MAGMA: %d/%d downloaded',sum(r.get('status')=='OK' and 'dataset_id' in r for r in records),len(public))
 return records
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',type=Path,default=ROOT);ap.add_argument('--refresh',action='store_true')
 args=ap.parse_args();logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s');download(args.output,args.refresh)
