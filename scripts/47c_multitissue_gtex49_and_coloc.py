#!/usr/bin/env python3
"""49-tissue tar scan, then metadata-verified nominal panel fetch. No extraction.
Fixed-SNP ranks are conditional on presence in significant-pair files; missing
pairs are censored, never interpreted as absent effects. See denominator fields.
"""
import argparse,importlib.util,tarfile,gzip,csv,io,re,json,subprocess,sys
from pathlib import Path
s=importlib.util.spec_from_file_location('common',Path(__file__).with_name('47_common.py'));c=importlib.util.module_from_spec(s);s.loader.exec_module(c)
ANCHORS=['LTBP3','CELF1','CLOCK','AKR1C2','RNF123','PLOD1']
TISSUES=['Nerve_Tibial','Artery_Tibial','Muscle_Skeletal','Whole_Blood','Skin_Not_Sun_Exposed_Suprapubic','Adipose_Subcutaneous','Cells_Cultured_fibroblasts']
NS=dict(zip(TISSUES,[532,584,706,670,604,581,483]))
META='https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv'
def num(x):
 try:return float(x)
 except (ValueError,TypeError):return None
def select(scan_only):
 traits={tr:list(c.rows(c.PROJ/f'results/final_tables_20261206/SMR_genomewide_{tr}.csv')) for tr in ['CTS','DPN']}
 instruments={r['gene_name']:r for r in traits['CTS']};instruments['PLOD1']=next(r for r in traits['DPN'] if r['gene_name']=='PLOD1')
 f=c.OUT/'SMR_96_nonMHC_CTS_coloc.csv';f=f if f.exists() else c.PROJ/'results/final_tables_20261206/SMR_96_nonMHC_CTS_coloc.csv'
 if f.exists():
  coloc=list(c.rows(f));chosen=[r for r in coloc if (num(r.get('PP_H4')) or 0)>=.7];chosen.sort(key=lambda r:-float(r['PP_H4']));priority=[r['gene_name'] for r in chosen]+['PLOD1']
  seen=set();reps=[]
  for r in chosen:
   group=r.get('locus_group') or r['stable_id']
   if group not in seen:reps.append(r['gene_name']);seen.add(group)
  panel=list(dict.fromkeys(ANCHORS+reps))[:15]
  state='final' if len(coloc)==96 and all(r.get('analysis_status')=='complete' for r in coloc) else 'provisional_partial_96_gene_coloc'
 else:
  if not scan_only:raise RuntimeError('Missing 96-gene coloc table; use --scan-only for explicitly provisional anchor scan')
  priority=ANCHORS;panel=ANCHORS;state='provisional_anchors_no_96_gene_coloc'
 return instruments,list(dict.fromkeys(priority)),panel,state

def scan(instruments,priority,panel,state):
 selected={instruments[n]['stable_id']:instruments[n] for n in set(priority+panel)}
 pattern=re.compile('|'.join(re.escape(g) for g in selected));detail={};counts={'egenes':0,'pairs':0};ts=set()
 with tarfile.open(c.PROJ/'data/raw/GTEx_v8/GTEx_Analysis_v8_eQTL.tar','r:') as archive:
  for m in archive:
   kind='egenes' if m.name.endswith('.v8.egenes.txt.gz') else 'pairs' if m.name.endswith('.v8.signif_variant_gene_pairs.txt.gz') else None
   if not kind:continue
   tissue=Path(m.name).name.split('.v8.')[0];ts.add(tissue);counts[kind]+=1
   with gzip.open(archive.extractfile(m),'rt') as f:
    header=f.readline().rstrip('\n').split('\t');gi=header.index('gene_id')
    for line in f:
     if not pattern.search(line):continue
     v=line.rstrip('\n').split('\t');gid=c.stable(v[gi])
     if gid not in selected:continue
     r=dict(zip(header,v));inst=selected[gid];d=detail.setdefault((gid,tissue),dict(stable_id=gid,gene_name=inst['gene_name'],tissue=tissue,qval=None,tissue_lead_p=None,fixed_snp_p=None,fixed_snp_slope=None,fixed_snp_present=False))
     if kind=='egenes':d['qval']=num(r['qval']);d['tissue_lead_p']=num(r['pval_nominal'])
     else:
      var=r['variant_id'].split('_');ch,pos,ref,alt=var[:4]
      if ch.removeprefix('chr')==inst['chrom'] and int(pos)==int(inst['pos']) and ((ref,alt)==(inst['ref'],inst['alt']) or (alt,ref)==(inst['ref'],inst['alt'])):
       p=num(r['pval_nominal']);sl=num(r['slope']);sign=1 if ref==inst['ref'] else -1
       if d['fixed_snp_p'] is None or p<d['fixed_snp_p']:d.update(fixed_snp_p=p,fixed_snp_slope=sl*sign,fixed_snp_present=True)
   print('Scanned',tissue,kind,flush=True)
 if counts!={'egenes':49,'pairs':49} or len(ts)!=49:raise RuntimeError(f'Expected 49 tissues, got {counts}')
 # Complete rectangular table: missing significant-pair records explicitly marked.
 for gid,inst in selected.items():
  for t in ts:detail.setdefault((gid,t),dict(stable_id=gid,gene_name=inst['gene_name'],tissue=t,qval=None,tissue_lead_p=None,fixed_snp_p=None,fixed_snp_slope=None,fixed_snp_present=False))
 c.write(c.OUT/'MultiTissue_GTEx49_eQTL_long.csv',detail.values())
 summary=[]
 for name in priority:
  inst=instruments[name];ds=[detail[(inst['stable_id'],t)] for t in sorted(ts)];sig=[d for d in ds if d['fixed_snp_p'] is not None];nerve=detail[(inst['stable_id'],'Nerve_Tibial')]
  np=nerve['fixed_snp_p'];ns=nerve['fixed_snp_slope'];rankp=1+sum(d['fixed_snp_p']<np for d in sig) if np is not None else None
  ranks=1+sum(abs(d['fixed_snp_slope'])>abs(ns) for d in sig) if ns is not None else None
  ne=sum(d['qval'] is not None and d['qval']<=.05 for d in ds);top=min(sig,key=lambda d:d['fixed_snp_p']) if sig else None
  comparable=[d for d in sig if d['fixed_snp_slope']!=0 and d['tissue']!='Nerve_Tibial']
  prop=sum(d['fixed_snp_slope']*ns>0 for d in comparable)/len(comparable) if ns and comparable else None
  summary.append(dict(gene_name=name,stable_id=inst['stable_id'],trait='DPN' if name=='PLOD1' else 'CTS',instrument_variant=f"{inst['chrom']}:{inst['pos']}:{inst['ref']}:{inst['alt']}",n_tissues_egene=ne,n_tissues_lead_snp_sig=len(sig),nerve_tibial_rank_by_p=rankp,nerve_tibial_rank_by_abs_slope=ranks,prop_sign_concordant=prop,sign_concordance_denominator=len(comparable),top_tissue_by_p=top['tissue'] if top else None,top_tissue_p=top['fixed_snp_p'] if top else None,nerve_tibial_p=np,nerve_tibial_specificity_class='Ubiquitous (>30 tissues)' if ne>30 else 'Nerve-enriched (top 3)' if rankp and rankp<=3 else 'Moderately shared' if rankp else 'Unavailable (fixed SNP not in nerve significant pairs)',rank_denominator=len(sig),rank_scope='fixed nerve SMR instrument; significant-pair-observed tissues only',selection_status=state))
 c.write(c.OUT/'MultiTissue_GTEx49_eQTL_specificity.csv',summary)
 (c.OUT/'GTEx49_scan_status.json').write_text(json.dumps(dict(tissues=49,members=counts,selection_status=state,priority_genes=priority,panel_genes=panel,source=str(c.PROJ/'data/raw/GTEx_v8/GTEx_Analysis_v8_eQTL.tar')),indent=2))
 return summary

def norm(x):return re.sub('[^a-z0-9]','',x.lower())
def metadata():
 path=c.CACHE/'tabix_ftp_paths.tsv'
 if not path.exists():
  data=c.retry(lambda:c.get(META));path.write_bytes(data)
 with open(path) as f:
  reader=csv.DictReader(f,delimiter='\t');rs=list(reader)
 LABEL_MAP={
  'Nerve_Tibial':'tibial nerve',
  'Artery_Tibial':'artery (tibial)',
  'Muscle_Skeletal':'muscle',
  'Whole_Blood':'blood',
  'Skin_Not_Sun_Exposed_Suprapubic':'skin (suprapubic)',
  'Adipose_Subcutaneous':'adipose',
  'Cells_Cultured_fibroblasts':'fibroblast',
 }
 mapping={}
 for tissue in TISSUES:
  if tissue=='Nerve_Tibial':mapping[tissue]=('QTD000286',c.URL);continue
  target_label=LABEL_MAP[tissue]
  matches=[(r['dataset_id'],r['ftp_path'].replace('ftp://','https://').replace('http://','https://'))
           for r in rs if r.get('study_id')=='QTS000015' and r.get('quant_method')=='ge' and r.get('tissue_label')==target_label]
  matches=list(dict.fromkeys(matches))
  if len(matches)!=1:raise RuntimeError(f'Metadata must uniquely verify {tissue} ({target_label}): found {matches}')
  mapping[tissue]=matches[0]
 c.write(c.OUT/'MultiTissue_verified_metadata.csv',[dict(tissue=t,qtd_id=q,url=u,metadata_source=META,sample_size=NS[t]) for t,(q,u) in mapping.items()]);return mapping

def panel_fetch(instruments,panel,state):
 try:mapping=metadata()
 except Exception as e:
  (c.OUT/'MultiTissue_panel_blocked.json').write_text(json.dumps(dict(status='blocked_comparator_metadata',error=str(e),metadata_url=META,selection_status=state),indent=2))
  mapping={t:('','') for t in TISSUES};mapping['Nerve_Tibial']=('QTD000286',c.URL)
 ws=c.windows();manifest=[]
 for tissue in TISSUES:
  qtd,url=mapping[tissue];index_path=c.CACHE/(qtd+'.all.tsv.gz.tbi');err=None;idx=None;header=None
  try:
   if not url:raise RuntimeError('Comparator QTD/path unverified: metadata unavailable')
   if not index_path.exists():
    local=c.BASECACHE/index_path.name
    index_path.write_bytes(local.read_bytes() if local.exists() else c.retry(lambda:c.get(url+'.tbi')))
   idx=c.TBI(index_path);header=c.retry(lambda:c.remote_header(url))
  except Exception as e:err=str(e)
  for name in panel:
   inst=instruments[name];w=ws[inst['stable_id']];dest=c.CACHE/f"{qtd}_{inst['stable_id']}_nominal.tsv.gz";error='';n=0
   try:
    if not dest.exists():
     data=[]
     # Reuse existing full nominal nerve cache, including PLOD1.
     if tissue=='Nerve_Tibial':
      for candidate in [c.CACHE/'QTD000286_96cts_smr_nominal.tsv.gz',c.BASECACHE/'QTD000286_candidates_nominal.tsv.gz']:
       if candidate.exists():
        data=[r for r in c.rows(candidate) if c.stable(r['gene_id'])==w['stable_id'] and w['start']<=int(r['position'])<=w['end']]
        if data:break
     if not data:
      if err:raise RuntimeError(err)
      data=c.retry(lambda:c.fetch_gene(url,idx,header,w))
     if not data:raise RuntimeError('No nominal rows')
     tmp=Path(str(dest)+'.tmp')
     with gzip.open(tmp,'wt') as f:
      wr=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');wr.writeheader();wr.writerows(data)
     tmp.replace(dest)
    n=sum(1 for _ in c.rows(dest))
    if not n:raise RuntimeError('Empty nominal cache')
   except Exception as e:error=str(e)
   manifest.append(dict(gene_name=name,stable_id=w['stable_id'],trait='DPN' if name=='PLOD1' else 'CTS',tissue=tissue,qtd_id=qtd,url=url,sample_size=NS[tissue],gene_chr=w['gene_chr'],tss=w['tss'],start=w['start'],end=w['end'],nominal_path=str(dest),n_rows=n,fetch_status='complete' if n else 'failed',error=error,selection_status=state))
 c.write(c.OUT/'MultiTissue_coloc_manifest.csv',manifest)
 return manifest

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--scan-only',action='store_true');ap.add_argument('--skip-scan',action='store_true');a=ap.parse_args();c.OUT.mkdir(parents=True,exist_ok=True);c.CACHE.mkdir(parents=True,exist_ok=True)
 inst,priority,panel,state=select(a.scan_only)
 if not a.skip_scan:scan(inst,priority,panel,state)
 if a.scan_only:return 0
 try:panel_fetch(inst,panel,state)
 except Exception as e:
  (c.OUT/'MultiTissue_panel_blocked.json').write_text(json.dumps(dict(status='blocked',error=str(e),metadata_url=META,selection_status=state),indent=2));print('Panel blocked:',e,file=sys.stderr);return 2
 rc=subprocess.call(['Rscript',str(Path(__file__).with_name('47d_multitissue_coloc.R'))])
 return rc or (2 if any(r['fetch_status']!='complete' for r in c.rows(c.OUT/'MultiTissue_coloc_manifest.csv')) else 0)
if __name__=='__main__':sys.exit(main())
