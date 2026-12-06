#!/usr/bin/env python3
"""Deterministic BGZF/virtual-offset/allele-independent transport checks."""
import importlib.util,struct,zlib,gzip,tempfile
from pathlib import Path
sp=importlib.util.spec_from_file_location('common',Path(__file__).with_name('47_common.py'));c=importlib.util.module_from_spec(sp);sp.loader.exec_module(c)
def bgzf(data):
 co=zlib.compressobj(wbits=-15);body=co.compress(data)+co.flush();n=18+len(body)+8
 return b'\x1f\x8b\x08\x04'+b'\0'*4+b'\0\xff'+struct.pack('<H',6)+b'BC'+struct.pack('<HH',2,n-1)+body+struct.pack('<II',zlib.crc32(data),len(data))
def main():
 a=b'header\nrow1\n';b=b'row2\nrow3\n';ba=bgzf(a);bb=bgzf(b)
 assert c.inflate_blocks(ba+bb)==a+b
 assert c.inflate_blocks(ba+bb,0,7,(len(ba)<<16)+5)==b'row1\nrow2\n'
 assert c.inflate_blocks(ba+bb[:-2])==a
 names=b'1\0';tbi=b'TBI\x01'+struct.pack('<8i',1,0,2,3,3,35,1,len(names))+names
 tbi+=struct.pack('<iIiQQiQ',1,0,1,7,(len(ba)<<16)+5,1,0)
 with tempfile.TemporaryDirectory(dir=c.OUT) as d:
  p=Path(d)/'x.tbi';p.write_bytes(gzip.compress(tbi));idx=c.TBI(p);assert idx.chunks('1',1,100)==[(7,(len(ba)<<16)+5)]
 real=c.TBI(c.BASECACHE/'QTD000286.all.tsv.gz.tbi');ws=c.windows();hs=c.hits();assert len(hs)==96
 for h in hs:
  w=ws[h['stable_id']];chunks=real.chunks(w['gene_chr'],w['start'],w['end']);assert chunks and all(a<b for a,b in chunks)
 print('PASS: BGZF CRC/decompression, virtual offsets across blocks, truncated tail handling, synthetic TBI, real TBI windows for all 96 genes')
if __name__=='__main__':main()
