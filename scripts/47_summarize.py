#!/usr/bin/env python3
import csv,json,hashlib,importlib.util
from pathlib import Path
s=importlib.util.spec_from_file_location('common',Path(__file__).with_name('47_common.py'));c=importlib.util.module_from_spec(s);s.loader.exec_module(c)
def main():
 z=list(c.rows(c.OUT/'SMR_96_nonMHC_CTS_coloc.csv'));assert len(z)==96
 complete=[r for r in z if r['analysis_status']=='complete'];sig=[r for r in complete if float(r['PP_H4'])>=.7]
 aud=list(c.rows(c.OUT/'SMR_nonMHC_audit_all_genes.csv'))
 # Independent standard-library BH check against R's p.adjust for every non-MHC gene.
 for tr in ['CTS','DPN','Tarsal']:
  rr=[r for r in aud if r['trait']==tr and r['in_mhc']=='FALSE'];rr.sort(key=lambda r:float(r['p_SMR']));n=len(rr);q=1.
  for i in range(n-1,-1,-1):
   q=min(q,float(rr[i]['p_SMR'])*n/(i+1));assert abs(q-float(rr[i]['q_SMR_nonMHC']))<1e-12
 status=list(c.rows(c.CACHE/'fetch_status_96cts.csv'));assert sum(r['status']=='complete' for r in status)>=len(complete)
 with __import__('gzip').open(c.BASECACHE/'QTD000286_candidates_nominal.tsv.gz','rt') as f:old=f.readline()
 with __import__('gzip').open(c.CACHE/'QTD000286_96cts_smr_nominal.tsv.gz','rt') as f:assert old==f.readline()
 out=dict(requested_genes=96,completed_coloc=len(complete),missing_nominal=96-len(complete),H4_ge_070=len(sig),locus_groups=len({r['locus_group'] for r in sig}),conservative_H4_ge_070=sum(float(r['PP_H4_p12_5e6'])>=.7 for r in complete),status='partial_network_blocked' if len(complete)<96 else 'complete',BH_validation='all three non-MHC families matched independent Python BH',nominal_schema='exact original header')
 panel=c.OUT/'MultiTissue_coloc_panel.csv'
 if panel.exists():
  pp=list(c.rows(panel));out['panel_rows']=len(pp);out['panel_complete']=sum(r['analysis_status']=='complete' for r in pp);out['panel_missing']=sum(r['analysis_status']!='complete' for r in pp)
 (c.OUT/'acceptance_summary.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
 files=sorted(p for p in Path(__file__).parent.glob('*') if p.is_file())
 (c.OUT/'scripts_SHA256SUMS.txt').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.resolve())+'\n' for p in files))
if __name__=='__main__':main()
