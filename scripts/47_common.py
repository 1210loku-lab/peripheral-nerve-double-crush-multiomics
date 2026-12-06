"""Standard-library-only GTEx helpers; coordinates are GRCh38, 1-based inclusive."""
import os,csv,gzip,struct,zlib,urllib.request,time,re
from pathlib import Path
PROJ=Path(os.environ.get('PROJ','.'))
OUT=Path(os.environ.get('OUT_DIR',PROJ/'results/final_tables_20261206'))
CACHE=Path(os.environ.get('CACHE_DIR',PROJ/'data/processed/GTEx_v8/nominal_cache'))
BASECACHE=PROJ/'data/processed/GTEx_v8/nominal_cache'
URL='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000286/QTD000286.all.tsv.gz'
def stable(s): return s.split('.')[0]
def rows(path):
 with (gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)) as f: yield from csv.DictReader(f,delimiter='\t' if '.tsv' in str(path) or '.txt' in str(path) else ',')
def write(path,data,fields=None):
 data=list(data); path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(data[0]));w.writeheader();w.writerows(data)
def windows():
 return {stable(r['gene_id']):dict(stable_id=stable(r['gene_id']),gene_name=r['gene_name'],gene_chr=r['gene_chr'].removeprefix('chr'),tss=int(r['gene_start'] if r['strand']=='+' else r['gene_end']),start=max(1,int(r['gene_start'] if r['strand']=='+' else r['gene_end'])-500000),end=int(r['gene_start'] if r['strand']=='+' else r['gene_end'])+500000) for r in rows(PROJ/'data/processed/GTEx_v8/GTEx_Analysis_v8_eQTL/Nerve_Tibial.v8.egenes.txt.gz')}
def mhc(r): return r['chrom'].removeprefix('chr')=='6' and 25000000<=int(r['pos'])<=35000000
def hits(): return [r for r in rows(PROJ/'results/final_tables_20261206/SMR_genomewide_CTS.csv') if float(r['q_SMR'])<=.05 and not mhc(r)]
def get(url):
 with urllib.request.urlopen(url,timeout=30) as f: return f.read()
def byte_range(url,start,end):
 req=urllib.request.Request(url,headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'})
 with urllib.request.urlopen(req,timeout=45) as f:
  cr=f.headers.get('Content-Range','')
  if f.status!=206 or not cr.startswith(f'bytes {start}-'): raise RuntimeError('Server did not honor HTTP Range: '+cr)
  b=f.read()
  if len(b)!=end-start+1: raise RuntimeError('Truncated HTTP Range')
  return b
class TBI:
 def __init__(self,path):
  b=Path(path).read_bytes();b=gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b
  if b[:4]!=b'TBI\x01': raise ValueError('Not TBI')
  n,fmt,self.colseq,self.colbeg,self.colend,self.meta,self.skip,ln=struct.unpack_from('<8i',b,4)
  self.names=b[36:36+ln].rstrip(b'\0').decode().split('\0');o=36+ln;self.refs={}
  if fmt & 0x10000: raise ValueError('Expected 1-based tabular index')
  for name in self.names:
   nb,=struct.unpack_from('<i',b,o);o+=4;bins={}
   for _ in range(nb):
    k,nc=struct.unpack_from('<Ii',b,o);o+=8
    bins[k]=[struct.unpack_from('<QQ',b,o+16*j) for j in range(nc)];o+=16*nc
   ni,=struct.unpack_from('<i',b,o);o+=4
   linear=struct.unpack_from('<'+'Q'*ni,b,o);o+=8*ni;self.refs[name]=(bins,linear)
 def chunks(self,chrom,start,end):
  chrom=chrom if chrom in self.refs else 'chr'+chrom
  bins,linear=self.refs[chrom];beg=start-1;en=end-1
  ks=[0]
  for shift,base in [(26,1),(23,9),(20,73),(17,585),(14,4681)]: ks.extend(range(base+(beg>>shift),base+(en>>shift)+1))
  lower=linear[beg>>14] if beg>>14<len(linear) else 0
  chunks=sorted((max(a,lower),b) for k in ks for a,b in bins.get(k,[]) if b>lower)
  merged=[]
  for a,b in chunks:
   if merged and a<=merged[-1][1]: merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
   else: merged.append((a,b))
  return merged

def inflate_blocks(raw,compressed_start=0,vo_start=None,vo_end=None):
 o=0;out=[]
 while o+18<=len(raw):
  if raw[o:o+2]!=b'\x1f\x8b': raise ValueError('Invalid BGZF')
  xl=struct.unpack_from('<H',raw,o+10)[0];j=o+12;stop=j+xl;bs=None
  while j<stop:
   key=raw[j:j+2];sz=struct.unpack_from('<H',raw,j+2)[0]
   if key==b'BC':bs=struct.unpack_from('<H',raw,j+4)[0]+1
   j+=4+sz
  if bs is None:raise ValueError('Missing BGZF BC field')
  if o+bs>len(raw):break
  block=zlib.decompress(raw[o:o+bs],31);co=compressed_start+o
  lo=(vo_start&65535) if vo_start is not None and co==(vo_start>>16) else 0
  hi=(vo_end&65535) if vo_end is not None and co==(vo_end>>16) else len(block)
  if vo_end is not None and co>(vo_end>>16):break
  out.append(block[lo:hi]);o+=bs
 return b''.join(out)
def remote_header(url):
 b=inflate_blocks(byte_range(url,0,65535)).decode();return b.splitlines()[0].lstrip('#').split('\t')
def fetch_gene(url,index,header,w):
 result={}
 for a,b in index.chunks(w['gene_chr'],w['start'],w['end']):
  raw=byte_range(url,a>>16,(b>>16)+65535)
  for line in inflate_blocks(raw,a>>16,a,b).decode().splitlines():
   if not line or line.startswith('#'):continue
   v=line.split('\t')
   if len(v)!=len(header):raise ValueError('Nominal row schema mismatch')
   r=dict(zip(header,v));gid=stable(r.get('gene_id') or r.get('molecular_trait_id',''))
   if gid==w['stable_id'] and r['chromosome'].removeprefix('chr')==w['gene_chr'] and w['start']<=int(r['position'])<=w['end']: result[line]=r
 return list(result.values())
def retry(fn,attempts=3):
 for i in range(attempts):
  try:return fn()
  except Exception:
   if i==attempts-1:raise
   time.sleep(2**i)
