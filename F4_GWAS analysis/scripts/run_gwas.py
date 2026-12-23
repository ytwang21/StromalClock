#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stable aging GWAS: full-score reference tests + expanded annotation overlaps.

16 gene sets; no domain/tissue filtering; no MAGMA executable is run.
Full-score HG and MW follow GWAS_map.py. Catalog/GENEasso are separate
HG-only families because they do not contain full gene score distributions.
"""
import shlex
import argparse, ast, gzip, hashlib, json, logging, os, re, shutil, sys, textwrap, zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
os.environ.setdefault('MPLCONFIGDIR','/tmp/stable_aging_gwas_mpl')
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, mannwhitneyu, norm, rankdata
from scipy.sparse import csr_matrix
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from fetch_expanded_traits import download
MODULE=Path(__file__).resolve().parents[1]
REPO=MODULE.parent
ROOT=REPO/'outputs/gwas'
SOURCE_BASE=None
REFERENCE=None
FEATURE_SOURCES={lin:REPO/'F3_Model features/tables'/short/'current_performance_first/performance_first_features.csv' for lin,short in [('Fibroblast','Fibro'),('Endothelial','Endo')]}
SUBTYPES={'Fibroblast':['qFibro','eFibro','iFibro','Myfibro'],'Endothelial':['ArtEC','CapEC','VenEC','LEC','EndoMT','MCs']}
FOCUS={'Fibroblast':['Myfibro_FMN1_eye','Myfibro_ARAP2_brain'],'Endothelial':['VenEC_DKK3_eye','ArtEC_ABCB1_brain']}
MAGMA_TOP_N=None
GENE_P_CUTOFF=.05
ZSTAT_CUTOFF=1.5
FDR_THRESHOLD=.25
GENERATED=set()
def mark(p):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);GENERATED.add(p.resolve());return p
def write(d,p):d.to_csv(mark(p),index=False)
def save(x,p):mark(p).write_text(json.dumps(x,indent=2,ensure_ascii=False,default=str)+'\n')
def textfile(s,p):mark(p).write_text(s)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def adjust(p):
 p=np.asarray(p,dtype=float);q=np.full(len(p),np.nan);b=q.copy();ok=np.isfinite(p)
 if ok.any():q[ok]=multipletests(p[ok],method='fdr_bh')[1];b[ok]=multipletests(p[ok],method='bonferroni')[1]
 return q,b
ref=SimpleNamespace(write=write,save=save)


ROOTS={
 'eye_disease':['MONDO:0005328','MONDO:0024458'],
 'brain_disease':['MONDO:0002602','MONDO:0005560','MONDO:0002025'],
 'Cardiovascular':['MONDO:0004995'], 'Immunological':['MONDO:0005046'],
 'Respiratory':['MONDO:0005087'], 'Gastrointestinal':['MONDO:0004335'],
 'Metabolic':['MONDO:0005066'], 'Endocrine':['MONDO:0005151'],
 'Skeletal':['MONDO:0002081'], 'Renal':['MONDO:0005240'], 'Cancer':['MONDO:0004992'],
 'Functional/biomarker':['EFO:0004503','EFO:0004529','EFO:0006941','EFO:0008354'],
}

PATTERNS={
 'aging_explicit':r'\b(?:aging|ageing|longevity|life\s?span|health\s?span|frail\w*|senescen\w*|telomer\w*|epigenetic age|biological age|phenotypic age|age acceleration|perceived age|facial age)\b',
 'eye_disease':r'\b(?:glaucoma|cataract\w*|macular degeneration|retinopath\w*|retinal detachment|retinitis\w*|keratoconus|uveitis|myopia|hypermetropia|hyperopia|astigmatism|optic atrophy|optic neuropath\w*|blindness|dry eye disease|ocular disease|eye disease)\b',
 'brain_disease':r'\b(?:alzheimer\w*|parkinson\w*|dementia|amyotrophic lateral sclerosis|multiple sclerosis|stroke|cerebrovascular\w*|epilep\w*|migraine\w*|schizophren\w*|bipolar\w*|depressi\w*|autis\w*|attention deficit\w*|glioma\w*|glioblastoma\w*|meningioma\w*|intracranial aneurysm|huntington\w*|frontotemporal\w*|neurodegenerat\w*)\b',
 'functional_aging':r'\b(?:grip strength|walking pace|gait speed|physical function|cognitive function|cognitive decline|memory performance|bone mineral density|bone density|osteoporosis|sarcopenia|lung function|forced expiratory|forced vital capacity|blood pressure|arterial stiffness|estimated glomerular|kidney function|renal function|c.reactive protein|cholesterol|triglyceride\w*|glycated hemoglobin|glycated haemoglobin)\b',
}

RX={k:re.compile(v,re.I) for k,v in PATTERNS.items()}

def canonical_id(s):
 s=s.strip().split()[0]
 if s.startswith('efo:EFO_'): return s[4:].replace('_',':')
 return s.replace('_',':')

def ontology(out):
 """Read asserted is_a edges only, and resolve root descendants iteratively."""
 nodes={}; children=defaultdict(set); current=None
 for line in (out/'resources/expanded/efo.obo').open():
  line=line.rstrip('\n')
  if line=='[Term]': current={}; continue
  if line.startswith('['): current=None; continue
  if current is None: continue
  if line.startswith('id: '):
   current['id']=canonical_id(line[4:]); nodes[current['id']]=current
  elif line.startswith('name: '): current['name']=line[6:]
  elif line.startswith('is_a: ') and 'id' in current:
   children[canonical_id(line[6:])].add(current['id'])
 descendants={}
 for category,roots in ROOTS.items():
  seen=set(roots); todo=list(roots)
  while todo:
   for c in children[todo.pop()]:
    if c not in seen: seen.add(c); todo.append(c)
  descendants[category]=seen
 roots=[dict(category=k,id=i,name=nodes.get(i,{}).get('name','MISSING')) for k,v in ROOTS.items() for i in v]
 assert all(r['name']!='MISSING' for r in roots)
 ref.write(pd.DataFrame(roots),out/'audit/expanded_traits/ontology_roots.csv')
 ref.save({'roots':ROOTS,'regex_rules':PATTERNS,'ontology_edges':'Asserted is_a; no synonym-only ancestry inference',
  'aging_broad_definition':'Explicit aging OR selected disease-domain/functional proxy. Broad proxy includes diseases occurring at many ages and is not a curated aging-specific list.',
  'brain_definition':'Central nervous system/brain/psychiatric ontology descendants OR explicit disease keywords; psychiatric and neurological disease are both retained.',
  'eye_definition':'Eye/visual-system disorder descendants OR explicit disease keywords; eye measurement alone does not imply disease.'},out/'audit/expanded_traits/classification_rules.json')
 return descendants

def classify(label,ids,desc):
 matches=[k for k,v in desc.items() if ids & v]
 textmatches=[k for k,rx in RX.items() if rx.search(label)]
 eye='eye_disease' in matches or 'eye_disease' in textmatches
 brain='brain_disease' in matches or 'brain_disease' in textmatches
 explicit='aging_explicit' in textmatches
 broad=explicit or eye or brain or bool(matches) or 'functional_aging' in textmatches
 domain=('Ophthalmological' if eye else 'Neurological/Psychiatric' if brain else 'Aging' if explicit else
         next((k for k in matches if k not in ['eye_disease','brain_disease']), 'Functional/biomarker' if 'functional_aging' in textmatches else 'Other'))
 return dict(aging_explicit=explicit,aging_broad_proxy=broad,eye_disease=eye,brain_disease=brain,
             eye_related=eye,brain_related=brain,domain=domain,
             classification_evidence=';'.join(['ontology:'+k for k in matches]+['keyword:'+k for k in textmatches]))

def split_ids(value):
 return {canonical_id(x) for x in re.findall(r'[A-Za-z][A-Za-z0-9]*[_:]\d+',str(value))}

def parse_genes(value,approved):
 # Catalog uses 'A - B' for intergenic flanks and ', ' for multiple overlaps.
 # Never split a hyphen within an actual HGNC gene symbol.
 if pd.isna(value): return set()
 return {g.strip().upper() for g in re.split(r'\s+-\s+|[,;|]',str(value)) if g.strip().upper() in approved}

def prepare_catalog(out,desc,approved):
 folder=out/'tables/expanded_traits/GWASCatalog'; folder.mkdir(parents=True,exist_ok=True)
 path=out/'data/expanded_traits/catalog_mapped_associations.csv.gz'; path.parent.mkdir(parents=True,exist_ok=True)
 genes=defaultdict(set); ids=defaultdict(set); studies=defaultdict(set); nrows=defaultdict(int); nsig=defaultdict(int)
 background=set(); raw_rows=0; significant_rows=0; unmapped_rows=0
 z=zipfile.ZipFile(out/'resources/expanded/catalog_associations.zip')
 members=[n for n in z.namelist() if n.endswith('.tsv')]; assert len(members)==1
 cols=['DISEASE/TRAIT','MAPPED_TRAIT_URI','MAPPED_GENE','P-VALUE','STUDY ACCESSION','SNPS']
 with gzip.open(path,'wt') as evidence:
  first=True
  for chunk in pd.read_csv(z.open(members[0]),sep='\t',usecols=cols,chunksize=100000,low_memory=False):
   raw_rows+=len(chunk); evidence_rows=[]
   for label,uri,mapped,pv,study,snp in chunk[cols].itertuples(index=False,name=None):
    if pd.isna(label): continue
    label=str(label).strip(); nrows[label]+=1; ids[label].update(split_ids(uri))
    if pd.notna(study): studies[label].add(str(study))
    gs=parse_genes(mapped,approved); background.update(gs)
    try: p=float(pv)
    except (ValueError,TypeError): continue
    if not 0<=p<=5e-8: continue
    significant_rows+=1; nsig[label]+=1; genes[label].update(gs)
    if not gs: unmapped_rows+=1
    evidence_rows.append(dict(trait=label,study=study,SNPS=snp,P=p,raw_mapped_gene=mapped,mapped_genes=';'.join(sorted(gs))))
   pd.DataFrame(evidence_rows).to_csv(evidence,index=False,header=first); first=False
   logging.info('Catalog parsed %d associations',raw_rows)
 rows=[]
 for label in sorted(nrows):
  gid='CAT_'+hashlib.sha256(label.encode()).hexdigest()[:16]
  rows.append(dict(GWAS_ID=gid,trait=label,source='GWASCatalog',analysis_unit='exact_reported_trait_union_across_studies',
   efo_ids=';'.join(sorted(ids[label])),study_ids=';'.join(sorted(studies[label])),n_studies=len(studies[label]),
   n_associations=nrows[label],n_significant_associations=nsig[label],n_trait_genes=len(genes[label]),
   gene_level_mw_available=False,source_gene_threshold='Lead SNP P<=5e-8; Ensembl positional mapped genes',
   download_url='https://www.ebi.ac.uk/gwas/docs/file-downloads/',**classify(label,ids[label],desc)))
 manifest=pd.DataFrame(rows); profiles={r.GWAS_ID:genes[r.trait] for r in manifest.itertuples()}
 ref.write(manifest,folder/'trait_manifest.csv')
 ref.write(pd.DataFrame([dict(GWAS_ID=r.GWAS_ID,trait=r.trait,genes=';'.join(sorted(profiles[r.GWAS_ID]))) for r in manifest.itertuples()]),folder/'trait_gene_sets.csv.gz')
 ref.save(dict(raw_associations=raw_rows,significant_association_rows=significant_rows,
   significant_rows_without_approved_mapped_genes=unmapped_rows,
   n_reported_trait_labels=len(manifest),n_unique_ontology_ids=len(set().union(*ids.values())),
   universe='Union of approved HGNC symbols mapped anywhere in this full source, before significance filtering; source annotation background, not all assayed genes',
   n_background_genes=len(background),aggregation='All studies with the exact same reported label are unioned. Composite traits retain their full label. Case variants are not automatically equated.'),folder/'source_qc.json')
 return manifest,profiles,background

def prepare_geneasso(out,desc,approved):
 folder=out/'tables/expanded_traits/GENEasso'; folder.mkdir(parents=True,exist_ok=True)
 cols=['DAGENA','Reported Trait','EFO Code','EFO Ontology Trait','Gene Symbol','Z-score','P-value']
 a=pd.read_csv(out/'resources/expanded/geneasso_magma.txt',sep='\t',usecols=cols,low_memory=False)
 a['Gene Symbol']=a['Gene Symbol'].astype(str).str.upper();a=a[a['Gene Symbol'].isin(approved)].copy()
 a['P-value']=pd.to_numeric(a['P-value'],errors='coerce');a=a[a['P-value'].between(0,1)]
 # Published download is truncated at 1e-5, NOT a full gene table.
 assert a['P-value'].max()<=1.00001e-5
 ref.write(a,out/'data/expanded_traits/geneasso_published_significant_genes.csv.gz')
 metadata=pd.DataFrame(json.loads((out/'resources/expanded/geneasso_traits.json').read_text())['data']['records'])
 assert metadata.daid.is_unique
 refs={}; rows=[]
 for r in metadata.itertuples():
  gid='GA_'+r.daid;label=str(r.reportedTrait);termids=split_ids(r.efoCode)
  rows.append(dict(GWAS_ID=gid,trait=label,source='GENEasso',analysis_unit='GWAS_dataset',efo_ids=';'.join(termids),
   study_ids=r.daid,n_studies=1,population=r.population,PMID=r.pmid,year=r.year,sample_size=r.sampleSize,
   gene_level_mw_available=False,source_gene_threshold='Published MAGMA gene P<1e-5; significant-only download',
   download_url='https://www.geneasso.net/api/download/static/MAGMA.download.txt',
   **classify(label+' '+str(r.efoOntologyTrait),termids,desc)))
 for daid,b in a.groupby('DAGENA'): refs['GA_'+str(daid)]=set(b['Gene Symbol'])
 # Retain zero-hit datasets in manifest AND all-testable family; do not hide them.
 for r in rows: refs.setdefault(r['GWAS_ID'],set());r['n_trait_genes']=len(refs[r['GWAS_ID']])
 manifest=pd.DataFrame(rows);ref.write(manifest,folder/'trait_manifest.csv')
 ref.write(pd.DataFrame([dict(GWAS_ID=r.GWAS_ID,trait=r.trait,genes=';'.join(sorted(refs[r.GWAS_ID]))) for r in manifest.itertuples()]),folder/'trait_gene_sets.csv.gz')
 ref.save(dict(n_metadata_datasets=len(metadata),n_metadata_unique_efo_traits=metadata.efoCode.nunique(),
   n_datasets_with_published_hits=sum(bool(v) for v in refs.values()),n_gene_rows=len(a),max_p=float(a['P-value'].max()),
   complete_gene_scores=False,MW_status='NOT_TESTABLE_TRUNCATED_GENE_STATISTICS',
   note='No missing genes are assigned artificial ZSTAT or P. Zero published hits are not evidence of a null GWAS.'),folder/'source_qc.json')
 return manifest,refs

def coverage(m):
 rows=[]
 for source,a in m.groupby('source'):
  for panel in ['all','aging_explicit','aging_broad_proxy','eye_disease','brain_disease']:
   b=a if panel=='all' else a[a[panel]]
   ids=set().union(*(split_ids(v) for v in b.efo_ids)) if len(b) else set()
   rows.append(dict(source=source,panel=panel,n_analysis_units=len(b),n_distinct_reported_labels=b.trait.nunique(),
     n_ontology_ids=len(ids),n_units_with_gene_hits=int(b.n_trait_genes.gt(0).sum())))
 return pd.DataFrame(rows)

def build_sets(out):
 sets={};meta=[];features=[];inputs=[]
 for lineage,expected in [('Fibroblast',724),('Endothelial',375)]:
  src=FEATURE_SOURCES[lineage];f=pd.read_csv(src)
  if len(f)!=expected or f.feature.duplicated().any():raise ValueError(f'Invalid stable features: {src}, {len(f)}')
  f['GWAS_input_gene']=f.feature.str.rsplit('_',n=1).str[-1].str.upper().str.strip()
  f['Celltype_general']=f.feature.str.split('_').str[0]
  f['Celltype']=f.feature.str.rsplit('_',n=1).str[0];f['Lineage']=lineage
  if not f.Gene.str.upper().str.strip().equals(f.GWAS_input_gene):raise ValueError('Feature/gene mismatch')
  if set(f.Celltype_general)-set(SUBTYPES[lineage]):raise ValueError('Unknown subtype')
  write(f,out/'inputs'/f'{lineage}_stable_features.csv');features.append(f)
  inputs.append(dict(lineage=lineage,path=str(src),sha256=sha(src),features=len(f)))
  for label,level,b in [('all','lineage',f)]+[(s,'subtype',f[f.Celltype_general.eq(s)]) for s in SUBTYPES[lineage]]+[(s,'celltype',f[f.Celltype.eq(s)]) for s in FOCUS[lineage]]:
   key=lineage+'__'+label;genes=set(b.GWAS_input_gene);sets[key]=genes
   meta.append(dict(gene_set=key,lineage=lineage,label=label,level=level,n_features=len(b),n_genes=len(genes)))
   textfile(''.join(g+'\n' for g in sorted(genes)),out/'gene_sets'/f'{key}.txt')
 assert len(sets)==16
 write(pd.concat(features),out/'tables/gwas_enrichment/stable_features_with_input_genes.csv')
 write(pd.DataFrame(meta),out/'tables/gwas_enrichment/query_gene_sets.csv')
 save(inputs,out/'audit/stable_feature_sources.json')
 return sets,pd.DataFrame(meta)

def full_profiles(out,source_base,desc):
 """Read original complete sc2 tables and additional public complete tables.
 Never fill unmeasured genes with zero or read truncated GENEasso as full.
 """
 profiles={};metadata=[];qc=[];background=set();frames={}
 mapping=pd.read_csv(source_base/'tables/gwas/GWAS_unique_trait_tissue.csv')
 mapping['GWAS_ID']=mapping.GWAS_ID.str.strip()
 for gid,b in mapping.groupby('GWAS_ID'):
  if b.trait.nunique()!=1 or b.domain.nunique()!=1:raise ValueError('Conflicting metadata '+gid)
 urls=pd.read_csv(source_base/'tables/gwas/gwas_download_url.tsv',sep='\t').drop_duplicates('GWAS_ID').set_index('GWAS_ID').GWAS_download_url.to_dict()
 # Full background is every SC_G_ table, just as the reference specifies.
 for p in sorted((source_base/'gwas').glob('SC_G_*/magma_gene.genes.out')):
  g=pd.read_csv(p,sep='\t',dtype={'GENE':str});g.GENE=g.GENE.str.strip().str.upper()
  if not np.isfinite(g[['ZSTAT','P']].to_numpy()).all():raise ValueError('Nonfinite full statistics '+str(p))
  if not g.P.between(0,1).all():raise ValueError('Invalid gene P '+str(p))
  frames[p.parent.name]=g[['GENE','ZSTAT','P']];background.update(g.GENE)
  if len(frames)%100==0:logging.info('Read %d local complete GWAS tables',len(frames))
 m=mapping.drop_duplicates('GWAS_ID')
 missing=set(m.GWAS_ID)-set(frames)
 if missing:raise ValueError('Missing sc2GWAS tables: '+str(sorted(missing)))
 for r in m.itertuples():
  b=mapping[mapping.GWAS_ID.eq(r.GWAS_ID)]
  flags=classify(r.trait,set(),desc);flags['domain']=r.domain
  metadata.append(dict(GWAS_ID=r.GWAS_ID,trait=r.trait,source='sc2GWAS',Tissue_type=';'.join(sorted(set(b.Tissue_type.dropna().astype(str)))),download_url=urls.get(r.GWAS_ID,''),**flags))
  profiles[r.GWAS_ID]=frames[r.GWAS_ID]
  p=source_base/'gwas'/r.GWAS_ID/'magma_gene.genes.out'
  qc.append(dict(GWAS_ID=r.GWAS_ID,source='sc2GWAS',path=str(p),sha256=sha(p),n_rows=len(profiles[r.GWAS_ID]),n_mapped_symbols=profiles[r.GWAS_ID].GENE.nunique(),n_unmapped_entrez_rows=0))
 del frames
 hgnc=pd.read_csv(out/'inputs/hgnc_complete_set.tsv',sep='\t',dtype=str,low_memory=False)
 hm=hgnc[hgnc.status.eq('Approved')&hgnc.entrez_id.notna()].copy()
 hm=hm[~hm.entrez_id.duplicated(keep=False)]
 emap=dict(zip(hm.entrez_id,hm.symbol.str.upper()))
 public=pd.read_csv(out/'resources/expanded/public_magma_metadata.csv',keep_default_na=False)
 # The upstream metadata omits labels for manually curated files. Retain the
 # source code alongside conservative display labels; never keep a blank trait.
 label_overrides={'Jansen2019.AD':"Alzheimer's disease",'Nelson2017.CAD':'Coronary artery disease',
  'Pardinas2018.SCZ':'Schizophrenia','Wightman2021':"Alzheimer's disease",'Wheeler2017.HA1C':'Glycated hemoglobin',
  'Yengo2018.Height':'Height'}
 blood_labels={'baso':'Basophil count','baso_p':'Basophil percentage','eo':'Eosinophil count','eo_p':'Eosinophil percentage',
  'hct':'Hematocrit','hgb':'Hemoglobin concentration','hlr':'High light scatter reticulocyte count','hlr_p':'High light scatter reticulocyte percentage',
  'irf':'Immature reticulocyte fraction','lymph':'Lymphocyte count','lymph_p':'Lymphocyte percentage',
  'mch':'Mean corpuscular hemoglobin','mchc':'Mean corpuscular hemoglobin concentration','mcv':'Mean corpuscular volume',
  'mono':'Monocyte count','mono_p':'Monocyte percentage','mpv':'Mean platelet volume','mrv':'Mean reticulocyte volume',
  'mscv':'Mean sphered corpuscular volume','neut':'Neutrophil count','neut_p':'Neutrophil percentage',
  'pct':'Plateletcrit','pdw':'Platelet distribution width','plt':'Platelet count','rbc':'Red blood cell count',
  'rdw_cv':'Red cell distribution width','ret':'Reticulocyte count','ret_p':'Reticulocyte percentage','wbc':'White blood cell count'}
 label_overrides.update({'Vuckovic2020.'+k:v for k,v in blood_labels.items()})
 save(dict(labels=label_overrides,reason='Upstream blank reported trait labels; original dataset IDs preserved',
  source_metadata_url='https://raw.githubusercontent.com/neurogenomics/MAGMA_Files_Public/master/metadata.csv',
  blood_trait_publication='https://pubmed.ncbi.nlm.nih.gov/32888494/'),out/'audit/public_trait_label_completion.json')
 for r in public.itertuples():
  p=out/'resources/expanded/public_magma'/(r.id+'.genes.out')
  if not p.exists():continue
  g=pd.read_csv(p,sep=r'\s+',comment='#',dtype={'GENE':str})
  if not {'GENE','ZSTAT','P'}<=set(g):raise ValueError('Missing public full gene statistics '+str(p))
  if len(g)<10000 or not (g.P>.05).any():
   qc.append(dict(GWAS_ID='PUB_'+r.id,source='MAGMA_Files_Public',path=str(p),sha256=sha(p),n_rows=len(g),
    status='EXCLUDED_TRUNCATED_PUBLIC_SCORES',min_gene_p=g.P.min(),max_gene_p=g.P.max()))
   logging.warning('Exclude truncated public gene table from full-score tests: %s (%d rows, max P=%g)',r.id,len(g),g.P.max())
   continue
  if not np.isfinite(g[['ZSTAT','P']].to_numpy()).all():raise ValueError('Invalid public statistics '+str(p))
  if not g.P.between(0,1).all():raise ValueError('Invalid public gene P')
  raw=g.GENE.str.strip();mapped=raw.map(emap);unmapped=mapped.isna()
  # Preserve assayed unknown genes in background and MW rows, with stable IDs.
  g.GENE=mapped.fillna('ENTREZ:'+raw)
  gid='PUB_'+r.id;profiles[gid]=g[['GENE','ZSTAT','P']];background.update(g.GENE)
  label=str(r.trait).strip() or label_overrides.get(r.id,r.id)
  flags=classify(label,split_ids(str(r.ontology)),desc)
  if r.id.startswith('Vuckovic2020.'):flags['domain']='Hematological'
  metadata.append(dict(GWAS_ID=gid,trait=label,trait_label_completed=not bool(str(r.trait).strip()),source='MAGMA_Files_Public',Tissue_type='',download_url=r.genes_out_url,original_dataset_id=r.id,PMID=r.pmid,population=r.population,sample_size=r.sample_size,year=r.year,**flags))
  qc.append(dict(GWAS_ID=gid,source='MAGMA_Files_Public',path=str(p),sha256=sha(p),n_rows=len(g),n_mapped_symbols=int((~unmapped).sum()),n_unmapped_entrez_rows=int(unmapped.sum())))
 manifest=pd.DataFrame(metadata);assert manifest.GWAS_ID.is_unique
 manifest['n_trait_genes']=[int(((profiles[x].P<.05)&(profiles[x].ZSTAT.abs()>1.5)).groupby(profiles[x].GENE).any().sum()) for x in manifest.GWAS_ID]
 write(mapping,out/'inputs/GWAS_unique_trait_tissue.csv')
 write(pd.read_csv(source_base/'tables/gwas/gwas_download_url.tsv',sep='\t'),out/'inputs/gwas_download_url.tsv')
 write(manifest,out/'tables/gwas_enrichment/scored_trait_manifest.csv')
 write(pd.DataFrame(qc),out/'audit/gwas_enrichment_input_qc.csv')
 write(pd.DataFrame({'gene':sorted(background)}),out/'tables/gwas_enrichment/union_background_genes.csv')
 logging.info('Full-score profiles: %d datasets, %d trait labels, %d background genes',len(profiles),manifest.trait.nunique(),len(background))
 return profiles,manifest,background

def compute_scores(out,sets,profiles,manifest,bg,args):
 rec=[];N=len(bg);info=manifest.set_index('GWAS_ID')
 for i,(gid,g) in enumerate(profiles.items(),1):
  hit=set(g.loc[(g.P<args.gene_p_cutoff)&(abs(g.ZSTAT)>args.zstat_cutoff),'GENE'])
  r=info.loc[gid];z=g.ZSTAT.to_numpy();symbols=g.GENE.to_numpy()
  for key,genes in sets.items():
   mask=g.GENE.isin(genes).to_numpy();inside=z[mask];outside=z[~mask]
   k=len(hit&genes);M=len(genes);Mq=len(genes&bg);K=len(hit)
   base=dict(gene_set=key,GWAS_ID=gid,trait=r.trait,domain=r.domain,source=r.source,
      N_background=N,M_input=M,M_input_in_background=Mq,n_trait_genes=K,n_measured_rows=len(inside),
      n_measured_unique=len(set(symbols[mask])),n_background_rows=len(outside),
      aging_explicit=r.aging_explicit,aging_broad_proxy=r.aging_broad_proxy,eye_disease=r.eye_disease,brain_disease=r.brain_disease,
      measured_input_genes=';'.join(sorted(set(symbols[mask]))),input_outside_background=';'.join(sorted(genes-bg)))
   p=float(hypergeom.sf(k-1,N,M,K)) if M and K and k else np.nan
   strict=float(hypergeom.sf(k-1,N,Mq,K)) if Mq else np.nan
   rec.append(dict(**base,method='hypergeom',Inter=k,inter_genes=';'.join(sorted(hit&genes)),p_value=p,strict_p_value=strict,
       statistic=np.nan,median_z_in=np.nan,median_z_bg=np.nan,status='EMPTY_QUERY' if not M else 'OK' if k else 'ZERO_OVERLAP_EXCLUDED_BY_REFERENCE'))
   u,p=mannwhitneyu(inside,outside,alternative='greater') if len(inside)>=3 and len(outside) else (np.nan,np.nan)
   rec.append(dict(**base,method='mannwhitney',Inter=len(inside),inter_genes=';'.join(sorted(set(symbols[mask]))),p_value=p,strict_p_value=p,
       statistic=u,median_z_in=float(np.median(inside)) if len(inside) else np.nan,median_z_bg=float(np.median(outside)) if len(outside) else np.nan,
       status='OK' if np.isfinite(p) else 'EMPTY_QUERY' if not M else 'FEWER_THAN_3_MEASURED_ROWS'))
  if i%100==0:logging.info('Computed full scores %d/%d',i,len(profiles))
 result=pd.DataFrame(rec)
 for _,b in result.groupby(['gene_set','method'],sort=False):
  for field,pcol in [('FDR','p_value'),('FDR_all_testable','strict_p_value')]:
   q,bon=adjust(b[pcol]);result.loc[b.index,field]=q
   result.loc[b.index,'Bonferroni' if field=='FDR' else 'Bonferroni_all_testable']=bon
  result.loc[b.index,'n_reference_BH_tests']=int(b.p_value.notna().sum())
 write(result,out/'tables/gwas_enrichment/all_results.csv.gz')
 return result

def overlap_source(out,sets,manifest,profiles,bg,source,meta,args):
 """Annotation HG: source-specific universes/families, no fabricated gene Z."""
 folder=out/'tables/expanded_traits'/source
 names=sorted(bg);index={g:i for i,g in enumerate(names)};N=len(names);rr=[];cc=[];gs=[]
 write(pd.DataFrame({'gene':names}),folder/'background_genes.csv')
 for i,r in enumerate(manifest.itertuples()):
  a=profiles[r.GWAS_ID]&bg;gs.append(a)
  for gene in a:rr.append(i);cc.append(index[gene])
 mat=csr_matrix((np.ones(len(rr),dtype=np.int32),(rr,cc)),shape=(len(manifest),N));K=np.asarray(mat.sum(axis=1)).ravel()
 summary=[];qmeta=meta.set_index('gene_set')
 for key,genes in sets.items():
  ix=[index[g] for g in genes&bg];k=np.asarray(mat[:,ix].sum(axis=1)).ravel() if ix else np.zeros(len(K),dtype=int)
  M=len(genes);Mq=len(genes&bg)
  p=np.where((k>0)&bool(M),hypergeom.sf(k-1,N,M,K),np.nan) if M else np.full(len(K),np.nan)
  strict=hypergeom.sf(k-1,N,Mq,K) if Mq else np.full(len(K),np.nan)
  f=manifest.copy();f['gene_set']=key;f['method']='hypergeom';f['N_background']=N;f['M_input']=M;f['M_input_in_background']=Mq
  f['n_published_trait_genes_before_background']=f.n_trait_genes;f['n_trait_genes']=K;f['Inter']=k;f['p_value']=p;f['strict_p_value']=strict
  f['FDR'],f['Bonferroni']=adjust(p);f['FDR_all_testable'],f['Bonferroni_all_testable']=adjust(strict)
  f['n_reference_BH_tests']=int(np.isfinite(p).sum());f['n_all_testable_BH_tests']=int(np.isfinite(strict).sum())
  f['inter_genes']=[';'.join(sorted(genes&a)) if n else '' for a,n in zip(gs,k)]
  f['input_outside_background']=';'.join(sorted(genes-bg))
  f['status']=np.where(not M,'EMPTY_QUERY',np.where(K==0,'NO_PUBLISHED_TRAIT_GENES',np.where(k==0,'ZERO_OVERLAP_EXCLUDED_BY_REFERENCE','OK')))
  stem=folder/'by_gene_set'/key
  write(f,stem/'hypergeom_all.csv.gz');write(f[f.Inter.gt(0)],stem/'gene_overlaps.csv')
  write(f[f.FDR.le(args.fdr_threshold)],stem/'hypergeom_reference_FDR025.csv')
  write(f[f.FDR_all_testable.le(args.fdr_threshold)],stem/'hypergeom_all_testable_FDR025.csv')
  q=SimpleNamespace(**qmeta.loc[key].to_dict(),gene_set=key)
  for panel in ['all','aging_explicit','eye_disease','brain_disease']:
   block=f if panel=='all' else f[f[panel].eq(True)]
   summary.append(draw(block,q,'hypergeom',source,panel,out,args,False))
  logging.info('%s %s: %d datasets, %d overlap, %d reference FDR hits',source,key,len(f),int((k>0).sum()),int(f.FDR.le(args.fdr_threshold).sum()))
 return summary

def scale_sizes(v):
 v=np.asarray(v,dtype=float)
 if not len(v):return v
 if np.ptp(v)<1e-9:return np.full(len(v),255.)
 lo,hi=np.quantile(v,[.05,.95])
 if hi-lo<1e-9:lo,hi=v.min(),v.max()
 return 60+390*np.sqrt(np.clip((v-lo)/(hi-lo+1e-9),0,1))

def draw(frame,q,method,source,panel,out,args,primary=True):
 eligible=frame[frame.FDR.le(args.fdr_threshold)].sort_values(['FDR','p_value','GWAS_ID'],kind='stable')
 d=eligible.head(args.top_show).copy();d['log_p']=-np.log10(d.FDR.clip(lower=1e-300));d['bubble_area']=scale_sizes(d.Inter)
 folder=out/'figures/gwas_enrichment'/q.gene_set if primary else out/'figures/expanded_traits'/source/panel/q.gene_set
 name=q.gene_set+('_gwas_mw' if method=='mannwhitney' else '_gwas_hypergeom')
 base=folder/name;stem=base if len(d) else base.with_name(base.name+'_no')
 fig,ax=plt.subplots(figsize=(max(8,min(15,.6*len(d)+3)),5),dpi=150)
 if len(d):
  domains=sorted(set(frame.domain.dropna()));colors=plt.get_cmap('tab20');palette={x:colors(i%20) for i,x in enumerate(domains)}
  ax.scatter(np.arange(len(d)),d.log_p,s=d.bubble_area,c=[palette[x] for x in d.domain],edgecolors='white',linewidths=1)
  labels=[textwrap.shorten(str(r.trait),width=75,placeholder='…')+' ['+r.GWAS_ID+']' for r in d.itertuples()]
  ax.set_xticks(np.arange(len(d)));ax.set_xticklabels(labels,rotation=35,ha='right',fontsize=8)
  ax.legend(handles=[Patch(facecolor=palette[x],label=x) for x in dict.fromkeys(d.domain)],title='Domain',loc='center left',bbox_to_anchor=(1.01,.5),frameon=False,fontsize=8)
  ax.set_ylim(0,max(.1,float(d.log_p.max())*1.16))
 else:
  message='No stable features / empty gene set' if not q.n_genes else f'No reference-mode results with FDR ≤ {args.fdr_threshold:g}'
  ax.text(.5,.5,message,ha='center',va='center',transform=ax.transAxes);ax.set_xticks([]);ax.set_ylim(0,1)
 method_label='Mann–Whitney' if method=='mannwhitney' else 'hypergeom'
 ax.set_title(f'{q.label} | {q.n_genes} genes | GWAS enrichment ({method_label})\n{source} | {panel} | FDR ≤ {args.fdr_threshold:g}',fontsize=11,weight='bold')
 ax.set_ylabel(r'$-\log_{10}(\mathrm{FDR})$');ax.grid(axis='y',ls=':',alpha=.4);ax.set_axisbelow(True)
 for side in ['top','right']:ax.spines[side].set_visible(False)
 fig.text(.01,.01,f'{len(frame):,} analysis units / {frame.trait.nunique():,} trait labels; top {args.top_show}; bubble area: relative gene count; full-family BH',fontsize=7)
 fig.tight_layout(rect=(0,.035,1,1))
 for ext in ['png','jpg','pdf']:fig.savefig(mark(Path(str(stem)+'.'+ext)),dpi=160,bbox_inches='tight')
 plt.close(fig)
 opposite=base.with_name(base.name+'_no') if len(d) else base
 for ext in ['png','jpg','pdf','svg']:
  p=Path(str(opposite)+'.'+ext)
  if p.exists():p.unlink()
 plotpath=Path(str(base)+'_plot_data.csv');write(d,plotpath)
 return dict(gene_set=q.gene_set,method=method,source=source,panel=panel,n_features=q.n_features,n_input=q.n_genes,
  n_analysis_units=len(frame),n_trait_labels=frame.trait.nunique(),n_tested=int(frame.p_value.notna().sum()),
  n_reference_fdr_le_threshold=len(eligible),n_strict_fdr_le_threshold=int(frame.FDR_all_testable.le(args.fdr_threshold).sum()),n_plotted=len(d),
  fdr_threshold=args.fdr_threshold,has_results=bool(len(d)),png=str(stem.relative_to(out))+'.png',jpg=str(stem.relative_to(out))+'.jpg',pdf=str(stem.relative_to(out))+'.pdf',plot_data=str(plotpath.relative_to(out)))
def reference_parity(out,sets,profiles,manifest,bg,result):
 """Execute original numeric functions only, on the same cached full inputs.
 No top-level reference code is run and no reference/source paths are written.
 """
 tree=ast.parse(REFERENCE.read_text());wanted={'run_gwas_enrichment','run_gwas_mannwhitney'}
 code=ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in wanted],type_ignores=[])
 ns=dict(np=np,hypergeom=hypergeom,mannwhitneyu=mannwhitneyu,multipletests=multipletests,
   MAGMA_TOP_N=None,GENE_P_CUTOFF=.05,ZSTAT_CUTOFF=1.5,FDR_THRESHOLD=.25,GWAS_ROOT='cache',
   _init_cache=lambda:None,os=SimpleNamespace(path=SimpleNamespace(join=os.path.join,exists=lambda p:True)),
   pd=SimpleNamespace(DataFrame=pd.DataFrame,read_csv=lambda p,**kwargs:profiles[Path(p).parent.name].copy()),
   _CACHE=dict(gwas_dirs=list(profiles),bg_genes=bg,trait_mapping=manifest.set_index('GWAS_ID'),valid_ids=set(profiles),download_map={}))
 exec(compile(code,str(REFERENCE),'exec'),ns)
 audit=[]
 for key in ['Fibroblast__all','Fibroblast__eFibro','Endothelial__ArtEC_ABCB1_brain','Endothelial__MCs']:
  for method,fn in [('hypergeom','run_gwas_enrichment'),('mannwhitney','run_gwas_mannwhitney')]:
   a=ns[fn](sorted(sets[key]),threshold=1.)
   b=result[result.gene_set.eq(key)&result.method.eq(method)&result.p_value.notna()]
   assert set(a.GWAS_ID if len(a) else [])==set(b.GWAS_ID),(key,method,'eligible ID mismatch')
   if len(b):
    a=a.set_index('GWAS_ID').loc[b.GWAS_ID]
    for col in ['Inter','p_value','FDR','Bonferroni']:
     np.testing.assert_allclose(a[col].to_numpy(),b[col].to_numpy(),rtol=1e-12,atol=1e-14,err_msg=key+' '+method+' '+col)
   audit.append(dict(gene_set=key,method=method,n_compared=len(b),passed=True))
 save(dict(reference_path=str(REFERENCE),reference_sha256=sha(REFERENCE),tested=audit,
  context='Original statistical functions; all full-score sources and union background; no domain/tissue filtering. HG positive-overlap-only BH as reference.',
  reporting_fix='MW inter_genes lists actually measured query genes, rather than every input gene.'),out/'audit/gwas_reference_validation.json')

def validate(out,sets,meta,main_summary,extra_summary):
 assert len(sets)==16 and len(main_summary)==32 and len(extra_summary)==128
 for row in main_summary+extra_summary:
  assert row['has_results']==bool(row['n_plotted'])
  for key in ['png','jpg','pdf','plot_data']:assert (out/row[key]).is_file(),row[key]
  assert Path(row['png']).stem.endswith('_no')== (not row['has_results'])
  d=pd.read_csv(out/row['plot_data'])
  assert len(d)==row['n_plotted'] and len(d)<=15
  if len(d):assert d.FDR.le(row['fdr_threshold']).all() and d.Inter.gt(0).all()
 assert int(meta[meta.lineage.eq('Fibroblast')&meta.level.eq('lineage')].n_features.iloc[0])==724
 assert int(meta[meta.lineage.eq('Endothelial')&meta.level.eq('lineage')].n_features.iloc[0])==375
 save(dict(status='PASS',n_gene_sets=16,n_main_figures=32,n_expanded_figures=128,n_image_files=480,
  parameter_checks=dict(MAGMA_TOP_N=None,GENE_P_CUTOFF=.05,ZSTAT_CUTOFF=1.5,FDR_THRESHOLD=.25),
  no_domain_filter=True,no_tissue_filter=True,no_empty_duplicate_variants=True),out/'audit/validation.json')

def replay_arguments(out,args):
 command=['--output',str(out),'--source-base',str(args.source_base.resolve()),'--hgnc',str(out/'inputs/hgnc_complete_set.tsv'),'--fibro-features',str(FEATURE_SOURCES['Fibroblast']),'--endo-features',str(FEATURE_SOURCES['Endothelial']),'--offline']
 if REFERENCE is not None:command+=['--reference',str(REFERENCE)]
 return command

def build_notebook(out,args):
 # Include both complete sources; use actual configured inputs for replay.
 script=Path(__file__).resolve()
 code=script.read_text().rsplit("\nif __name__ == '__main__':",1)[0]
 fetchcode=(script.parent/'fetch_expanded_traits.py').read_text().split("if __name__=='__main__':")[0]
 code=code.replace('from fetch_expanded_traits import download','',1)
 setup=f'from pathlib import Path\n__file__={str(script)!r}\n'
 def cell(kind,value):return dict(cell_type=kind,metadata={},source=value.splitlines(True),**({'outputs':[],'execution_count':None} if kind=='code' else {}))
 cells=[cell('markdown','# Stable aging GWAS pipeline\n\nComplete source and configured replay. Install the module requirements and provide the documented resource snapshots. No new MAGMA scores are calculated.\n'),cell('code',setup+fetchcode),cell('code',code),cell('code',f'status = main({replay_arguments(out,args)!r})\nstatus\n')]
 for i,c in enumerate(cells):c['id']=f'gwas-{i}'
 for c in cells:
  if c['cell_type']=='code':ast.parse(''.join(c['source']))
 save(dict(nbformat=4,nbformat_minor=5,metadata=dict(kernelspec=dict(name='python3',display_name='Python 3',language='python')),cells=cells),out/'Stable_aging_GWAS_pipeline.ipynb')

def reports(out,meta,coverage_table,main_summary,extra_summary,args):
 def table(df):
  # No tabulate dependency in the supplied GWAS conda environment.
  cols=list(df.columns);return '| '+' | '.join(cols)+' |\n| '+' | '.join(['---']*len(cols))+' |\n'+''.join('| '+' | '.join(str(x) for x in row)+' |\n' for row in df.itertuples(index=False,name=None))
 s=pd.DataFrame(main_summary);counts=coverage_table[coverage_table.panel.eq('all')]
 report='# GWAS 分析结果\n\n'+table(counts.drop(columns=['n_ontology_ids'],errors='ignore'))+'\n基因集合（feature 数与去重后的 gene 数分开统计）：\n\n'+table(meta)+'\n主图：\n\n'+table(s[['gene_set','method','n_tested','n_reference_fdr_le_threshold','n_strict_fdr_le_threshold','n_plotted']])
 report+='\n每个集合的两张主图使用相同完整统计数据源；扩展 Catalog/GENEasso 的超几何结果另按来源保存。不同来源的数目不能相加后称为独立 trait 数；同一研究可有多个分析，来源之间也可能重叠。\n\nMCs 在输入 stable features 中为 0，保留空集合和 `_no` 图，不引入其他亚型基因。\n'
 textfile(report,out/'RESULTS.md')
 index='# GWAS 图片索引\n\n'+''.join(f"- {r['gene_set']} / {r['method']} / {r['source']} / {r['panel']}: [PNG]({r['png']}) · [PDF]({r['pdf']})\n" for r in main_summary+extra_summary)
 textfile(index,out/'FIGURE_INDEX.md')
 readme='''# Stable aging GWAS pipeline

运行环境：安装本模块 requirements.txt 的 Python 环境。
`run_gwas.py` 是完整分析，`fetch_expanded_traits.py` 是标准库下载器；Notebook 包含这两份完整源码。

输入是两个 performance_first_features.csv 原文件，Fibroblast 724 行、Endothelial 375 行。
按 feature 最后一个下划线后的符号提取基因并去重，不把 feature 数当 gene 数。
Myofibro 对应源文件的 Myfibro；MyfibroFMN1_eye 对应 Myfibro_FMN1_eye。
本次 16 集合仅包含两种谱系整体、4+6 亚型、4 个重点 celltype，不包括跨谱系合并。

完整统计来源：本地全部 sc2GWAS，以及 MAGMA_Files_Public 中成功下载并通过完整性检查的公开表。
不筛选 domain、不筛选 Tissue_type。背景是完整统计表中所有测量基因的并集。
公开文件的 Entrez ID 使用 HGNC 映射，未映射的测量基因保留为 ENTREZ:ID，仍计入背景。
HGNC 不用于改写用户输入基因符号。本地 source 只读。

参数：MAGMA_TOP_N=None；gene P<0.05 且 |ZSTAT|>1.5；FDR≤0.25；Top 15。
超几何 P=hypergeom.sf(k-1,N,M,K)，M 是完整输入去重基因数，与原脚本一致。
原脚本先排除 k=0 再对各集合做 BH；主列 FDR 严格保留这个行为，它是对观察到 overlap 的检验族校正。
同时保留 FDR_all_testable：输入限制在实际背景、包括零交集的完整可检验族。
它同时改变背景限定与校正族，两者的影响方向可能相反，发现数不一定更少；历史字段中的 strict 仅表示这项敏感性分析。
Mann–Whitney 使用完整表的输入基因行 vs 其余基因行，单侧 greater，至少 3 行输入基因。
两种检验按 gene set、method 分别 BH；主图把全部完整统计来源作为一个检验族。
每个重点疾病面板使用全来源的既有 FDR，不在挑选子类后重新校正。

Catalog 为完整官方 association release 中精确 reported trait label 的跨研究 mapped-gene 并集，SNP P≤5e-8。
Catalog 背景为全发布版本能映射到 approved HGNC 的基因并集，它是注释背景而非全体被测基因。
GENEasso 为官方公开 P<1e-5 的截断 MAGMA 关联基因表，按数据集区分。
GENEasso 的背景借用独立完整统计表的测量基因并集，这是建模假设，不能推断其所有 GWAS 都测量了这些基因。
两者单独做 overlap/HG，不用于 MW，不使用不存在的完整 ZSTAT，不把 SNP P 当 gene P。
不同来源阈值不能机械统一为 0.05；只有完整 gene-level 表适用原脚本的两个阈值。
扩展来源全部 traits 均进入分析；ontology 和关键词只用于结果分类，不作为分析纳入筛选。
aging_explicit 表示直接衰老/寿命等术语；aging_broad_proxy 仅为宽泛疾病/功能代理，不能说都是衰老特异 traits。

主结果：tables/gwas_enrichment/all_results.csv.gz；每个集合的完整表和阈值表在 by_gene_set。
主图：figures/gwas_enrichment/<gene_set>/，每集合 MW、HG 两图，均保存 PNG/JPG/PDF 和画图 CSV。
扩展 HG：tables/expanded_traits/<source>/，图片在 figures/expanded_traits/<source>/<panel>/。
每来源有 all、aging_explicit、eye_disease、brain_disease 四个面板，FDR 族不变。
无符合阈值结果的图片使用 `_no` 后缀，同时删除相反旧命名；无结果不等于没有生物学关系。
FDR 是 0–1 的非负校正值，不表示正负效应；本处 ZSTAT 也是基因关联强度，不能解读为增加/减少疾病风险。
读已有预计算 MAGMA gene tables，不运行 MAGMA 软件、不做新的 MAGMA gene-set regression。

```
source .venv/bin/activate
cd /path/to/StromalClock
nohup python -u run_gwas.py --refresh --clean-obsolete > nohup.log 2>&1 &
# 使用本次已下载快照复现：
nohup python -u run_gwas.py --offline --clean-obsolete > nohup.log 2>&1 &
```

--clean-obsolete 仅在分析及验证通过后清理当前输出根目录中不属于本流程的旧文件，删除列表保存 audit/removed_obsolete_files.csv。
resources/expanded/download_manifest.json 记录下载成功、失败、来源 URL 与 SHA256，失败下载不计入覆盖。
GWAS Atlas 官方三个站点如不可访问，将记录失败，不把网页声称的 4,756 项计为已分析。
audit/gwas_reference_validation.json 为直接执行原脚本统计函数的数值一致性验证。
'''
 command=shlex.join([sys.executable,str(Path(__file__).resolve())]+replay_arguments(out,args))
 readme=re.sub(r'```\nsource \.venv/bin/activate.*?```','```bash\n'+command+'\n```',readme,flags=re.S)
 readme=readme.replace('audit/gwas_reference_validation.json 为直接执行原脚本统计函数的数值一致性验证。','audit/gwas_reference_validation.json 记录是否提供原始 reference 并执行一致性验证；未提供时不声称验证已完成。')
 textfile(readme,out/'README.md')
 textfile('#!/usr/bin/env bash\nset -euo pipefail\nnohup '+command+' > '+shlex.quote(str(out/'nohup.log'))+' 2>&1 &\necho "PID=$!"\n',out/'run_nohup.sh')
 textfile((MODULE/'requirements.txt').read_text(),out/'requirements.txt')


def cleanup(out):
 """Remove only stale output files inside this explicitly authorized directory."""
 removed=[]
 for p in out.rglob('*'):
  if p.is_file() and p.resolve() not in GENERATED:
   removed.append(dict(path=str(p.relative_to(out)),bytes=p.stat().st_size));p.unlink()
 for p in sorted(out.rglob('*'),key=lambda p:len(p.parts),reverse=True):
  if p.is_dir() and not any(p.iterdir()):p.rmdir()
 write(pd.DataFrame(removed,columns=['path','bytes']),out/'audit/removed_obsolete_files.csv')
 logging.info('Removed %d obsolete files inside %s',len(removed),out)

def main(argv=None):
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--fibro-features',type=Path,default=FEATURE_SOURCES['Fibroblast'])
 parser.add_argument('--endo-features',type=Path,default=FEATURE_SOURCES['Endothelial'])
 parser.add_argument('--hgnc',type=Path,help='Versioned HGNC complete-set TSV; required unless cached under output/inputs')
 parser.add_argument('--reference',type=Path,help='Optional separately obtained original GWAS_map.py for exact reference parity')
 parser.add_argument('--check-inputs',action='store_true',help='Check feature tables and input paths without downloads or output writes')
 parser.add_argument('--output',type=Path,default=ROOT);parser.add_argument('--source-base',type=Path,default=SOURCE_BASE)
 parser.add_argument('--offline',action='store_true');parser.add_argument('--refresh',action='store_true')
 parser.add_argument('--clean-obsolete',action='store_true');parser.add_argument('--gene-p-cutoff',type=float,default=GENE_P_CUTOFF)
 parser.add_argument('--zstat-cutoff',type=float,default=ZSTAT_CUTOFF);parser.add_argument('--fdr-threshold',type=float,default=FDR_THRESHOLD)
 parser.add_argument('--top-show',type=int,default=15)
 global REFERENCE
 args=parser.parse_args(argv);FEATURE_SOURCES.update(Fibroblast=args.fibro_features.resolve(),Endothelial=args.endo_features.resolve());REFERENCE=args.reference.resolve() if args.reference else None
 for lineage,expected in [('Fibroblast',724),('Endothelial',375)]:
  f=pd.read_csv(FEATURE_SOURCES[lineage])
  if len(f)!=expected or f.feature.duplicated().any():parser.error('Invalid current feature table: '+lineage)
 if args.check_inputs:
  print(json.dumps(dict(feature_tables={lin:str(path) for lin,path in FEATURE_SOURCES.items()},source_base=str(args.source_base) if args.source_base else None,hgnc=str(args.hgnc) if args.hgnc else None,reference_parity_requested=REFERENCE is not None,downloads_performed=False),indent=2));return
 if args.source_base is None or not args.source_base.is_dir():parser.error('--source-base must supply complete sc2GWAS gene-statistic tables and source metadata')
 out=args.output.resolve();hgnc=args.hgnc.resolve() if args.hgnc else out/'inputs/hgnc_complete_set.tsv'
 if not hgnc.is_file():parser.error('Supply --hgnc /path/to/versioned/hgnc_complete_set.tsv')
 if REFERENCE is not None and not REFERENCE.is_file():parser.error('--reference file is unavailable')
 out.mkdir(parents=True,exist_ok=True);GENERATED.clear();(out/'inputs').mkdir(exist_ok=True)
 if hgnc!=out/'inputs/hgnc_complete_set.tsv':shutil.copyfile(hgnc,out/'inputs/hgnc_complete_set.tsv')
 if (args.gene_p_cutoff,args.zstat_cutoff,args.fdr_threshold,args.top_show)!=(.05,1.5,.25,15):parser.error('This validated reference pipeline fixes P=.05, |Z|=1.5, FDR=.25, top=15')
 logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.StreamHandler(),logging.FileHandler(mark(out/'pipeline.log'),mode='w')],force=True)
 logging.getLogger('fontTools').setLevel(logging.WARNING)
 save(dict(status='RUNNING',started_utc=datetime.now(timezone.utc).isoformat()),out/'run_status.json')
 if not args.offline:download(out,args.refresh)
 for name in ['run_gwas.py','fetch_expanded_traits.py','validate_outputs.py','nohup.log','fetch.log','inputs/hgnc_complete_set.tsv']:
  if (out/name).exists():GENERATED.add((out/name).resolve())
 dl=out/'resources/expanded/download_manifest.json'
 GENERATED.add(dl.resolve())
 for r in json.loads(dl.read_text()):
  if r.get('file') and (out/r['file']).exists():GENERATED.add((out/r['file']).resolve())
 # HGNC is an existing approved annotation snapshot; record exact provenance hash.
 save(dict(file='inputs/hgnc_complete_set.tsv',sha256=sha(out/'inputs/hgnc_complete_set.tsv'),source_url='https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt'),out/'audit/hgnc_provenance.json')
 if REFERENCE is not None:shutil.copy2(REFERENCE,mark(out/'audit/GWAS_map.reference.py'))
 desc=ontology(out);sets,meta=build_sets(out)
 profiles,scored_manifest,bg=full_profiles(out,args.source_base,desc)
 results=compute_scores(out,sets,profiles,scored_manifest,bg,args)
 if REFERENCE is not None:reference_parity(out,sets,profiles,scored_manifest,bg,results)
 else:save(dict(available=False,tested=[],reason='Original third-party reference not supplied; no exact-reference parity claimed'),out/'audit/gwas_reference_validation.json')
 main_summary=[]
 for q in meta.itertuples():
  for method in ['mannwhitney','hypergeom']:
   b=results[results.gene_set.eq(q.gene_set)&results.method.eq(method)]
   folder=out/'tables/gwas_enrichment/by_gene_set'/q.gene_set;stem=q.gene_set+('_gwas_mw' if method=='mannwhitney' else '_gwas_hypergeom')
   write(b,folder/(stem+'_all.csv'));write(b[b.FDR.le(args.fdr_threshold)].sort_values(['FDR','p_value']),folder/(stem+'.csv'))
   write(b[b.FDR_all_testable.le(args.fdr_threshold)].sort_values('FDR_all_testable'),folder/(stem+'_all_testable_FDR.csv'))
   main_summary.append(draw(b,q,method,'All full-score sources','all',out,args,True))
 write(pd.DataFrame(main_summary),out/'tables/gwas_enrichment/gwas_summary.csv')
 del profiles,results
 approved=set(pd.read_csv(out/'inputs/hgnc_complete_set.tsv',sep='\t',low_memory=False).query('status == "Approved"').symbol.str.upper())
 catalog,catgenes,catbg=prepare_catalog(out,desc,approved)
 ga,gagenes=prepare_geneasso(out,desc,approved)
 # Failure and coverage denominators include entries lacking published mapped genes.
 counts=coverage(pd.concat([scored_manifest.assign(efo_ids=''),catalog,ga],ignore_index=True))
 write(counts,out/'tables/expanded_traits/trait_coverage.csv')
 extra=overlap_source(out,sets,catalog,catgenes,catbg,'GWASCatalog',meta,args)
 del catalog,catgenes
 extra+=overlap_source(out,sets,ga,gagenes,bg,'GENEasso',meta,args)
 write(pd.DataFrame(extra),out/'tables/expanded_traits/figure_summary.csv')
 validate(out,sets,meta,main_summary,extra)
 reports(out,meta,counts,main_summary,extra,args);build_notebook(out,args)
 status=dict(status='COMPLETE',validation_status='PASS',finished_utc=datetime.now(timezone.utc).isoformat(),python=sys.executable,python_version=sys.version,
  n_gene_sets=16,n_main_figures=32,n_expanded_figures=128,n_full_score_datasets=len(scored_manifest),n_full_score_trait_labels=scored_manifest.trait.nunique(),
  full_score_sources=scored_manifest.source.value_counts().to_dict(),catalog_release=json.loads((out/'resources/expanded/catalog_metadata.json').read_text())['data_release_date'],
  expanded_source_coverage=counts[counts.source.isin(['GWASCatalog','GENEasso'])].to_dict('records'),
  n_main_no_results=sum(not r['has_results'] for r in main_summary),no_domain_filter=True,no_tissue_filter=True,
  MAGMA_TOP_N=None,GENE_P_CUTOFF=.05,ZSTAT_CUTOFF=1.5,FDR_THRESHOLD=.25,formal_magma_run=False,parameters=vars(args))
 save(status,out/'run_status.json')
 if args.clean_obsolete:cleanup(out)
 manifest=[dict(path=str(p.relative_to(out)),bytes=p.stat().st_size) for p in sorted(GENERATED) if p.is_file() and p.is_relative_to(out)]
 write(pd.DataFrame(manifest),out/'FILE_MANIFEST.csv')
 logging.info('COMPLETE: %d full-score datasets; %d gene sets; 32 main + 128 expanded figures',len(scored_manifest),len(sets))
 return status

if __name__ == '__main__':
 main()
