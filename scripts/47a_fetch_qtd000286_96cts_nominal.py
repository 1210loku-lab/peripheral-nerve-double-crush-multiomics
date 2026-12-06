#!/usr/bin/env python3
import importlib.util,gzip,csv,sys
from pathlib import Path
s=importlib.util.spec_from_file_location('common',Path(__file__).with_name('47_common.py'));c=importlib.util.module_from_spec(s);s.loader.exec_module(c)
def main():
 c.CACHE.mkdir(parents=True,exist_ok=True);c.OUT.mkdir(parents=True,exist_ok=True)
 hs=c.hits();assert len(hs)==96, f'Expected 96, found {len(hs)}';ws=c.windows();wanted={x['stable_id'] for x in hs};cached={k:[] for k in wanted}
 old=c.BASECACHE/'QTD000286_candidates_nominal.tsv.gz'
 with gzip.open(old,'rt') as f:
  reader=csv.DictReader(f,delimiter='\t');header=reader.fieldnames
  for r in reader:
   gid=c.stable(r['gene_id']);w=ws.get(gid)
   if gid in cached and w and r['chromosome'].removeprefix('chr')==w['gene_chr'] and w['start']<=int(r['position'])<=w['end']:cached[gid].append(r)
 index=c.TBI(c.BASECACHE/'QTD000286.all.tsv.gz.tbi');network_error=None
 if any(not v for v in cached.values()):
  try:
   remote=c.retry(lambda:c.remote_header(c.URL))
   if remote!=header:raise ValueError('Remote header differs from existing cache')
  except Exception as e:network_error=str(e)
 status=[];dest=c.CACHE/'QTD000286_96cts_smr_nominal.tsv.gz';tmp=Path(str(dest)+'.tmp')
 with gzip.open(tmp,'wt') as f:
  writer=csv.DictWriter(f,fieldnames=header,delimiter='\t');writer.writeheader()
  for h in hs:
   gid=h['stable_id'];data=cached[gid];source='existing_candidates_cache' if data else 'HTTP_Range';error=''
   if not data:
    try:
     if network_error:raise RuntimeError(network_error)
     data=c.retry(lambda:c.fetch_gene(c.URL,index,header,ws[gid]))
     if not data:raise RuntimeError('No nominal rows in window')
    except Exception as e:error=str(e)
   writer.writerows(data);status.append(dict(stable_id=gid,gene_name=h['gene_name'],n_rows=len(data),source=source,status='complete' if data else 'failed',error=error))
 tmp.replace(dest);c.write(c.CACHE/'fetch_status_96cts.csv',status)
 c.write(c.OUT/'96cts_windows.csv',[ws[h['stable_id']] for h in hs]);print('Complete:',sum(r['status']=='complete' for r in status),'/96; output:',dest)
 return 0 if all(r['status']=='complete' for r in status) else 2
if __name__=='__main__':sys.exit(main())
