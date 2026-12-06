"""Repair redundant Quartz clipping frames and enlarge panel letters only.

All non-tag PDF drawing bytes remain unchanged except redundant full-page
clipping and an oversized background path. Quartz remains the source device.
"""
from pathlib import Path
import argparse,re,json,math
from collections import Counter
import fitz,numpy as np
from pypdf import PdfReader,PdfWriter
from pypdf.generic import DecodedStreamObject,NameObject

ap=argparse.ArgumentParser();ap.add_argument('source');ap.add_argument('output');ap.add_argument('--scratch',required=True);ap.add_argument('--reference-width-pt',type=float,default=595.276);ap.add_argument('--panel-size-pt',type=float,default=18)
a=ap.parse_args();source=Path(a.source);output=Path(a.output);scratch=Path(a.scratch);scratch.mkdir(parents=True,exist_ok=True)
original=fitz.open(source);page=original[0];W,H=page.rect.width,page.rect.height
reader=PdfReader(source);assert 'Quartz' in reader.metadata.get('/Producer',''), 'Expected the original Quartz PDF'
writer=PdfWriter();writer.clone_document_from_reader(reader);wp=writer.pages[0]
raw=reader.pages[0].get_contents().get_data()
N=rb'[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?'
clip=re.compile(rb'(?P<q>\bq\s+)0(?:\.0*)?\s+0(?:\.0*)?\s+(?P<w>'+N+rb')\s+(?P<h>'+N+rb')\s+re\s+W\*?\s+n\b')
clips_removed=0
def remove_clip(m):
    global clips_removed
    if abs(float(m['w'])-W)<.01 and abs(float(m['h'])-H)<.01:
        clips_removed+=1;return m['q']
    return m[0]
clean=clip.sub(remove_clip,raw)
# Quartz's oversized device background can extend 72 times beyond the page.
bg=re.compile(rb'0\s+(?P<top>'+N+rb')\s+m\s+(?P<right>'+N+rb')\s+(?P=top)\s+l\s+(?P=right)\s+(?P<bottom>'+N+rb')\s+l\s+0\s+(?P=bottom)\s+l\s+h\s+f\b')
backgrounds_fixed=0
def repair_bg(m):
    global backgrounds_fixed
    if abs(float(m['top'])-H)<.01 and float(m['right'])>W*10 and float(m['bottom'])<-H*10:
        backgrounds_fixed+=1;return f'0 0 {W:.6f} {H:.6f} re f'.encode()
    return m[0]
clean=bg.sub(repair_bg,clean)
assert clips_removed>0

def save(data,path):
    stream=DecodedStreamObject();stream.set_data(data)
    wp[NameObject('/Contents')]=writer._add_object(stream)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('wb') as f:writer.write(f)

intermediate=scratch/(source.stem+'_clipfix.pdf');save(clean,intermediate)
clip_fixed=fitz.open(intermediate);checks=[]
for scale in [2,4]:
    x=original[0].get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=True)
    y=clip_fixed[0].get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=True)
    exact=x.samples==y.samples
    assert exact, f'Redundant-frame repair changed the rendering at {72*scale} DPI'
    checks.append({'dpi':72*scale,'clip_repair_pixel_identical':True})
clip_fixed.close()

def spans(pg):
    return [s for b in pg.get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans']]
oldspans=spans(page)
tags=[s for s in oldspans if re.fullmatch('[A-Z]',s['text'].strip()) and abs(s['size']-12)<.02 and 'Arial-Bold' in s['font']]
assert 4<=len(tags)<=8
assert len(set(s['text'] for s in tags))==len(tags)
tagmap={s['text']:s for s in tags};newsize=a.panel_size_pt
body=[s for s in oldspans if s not in tags]
row_groups={}
for s in tags:row_groups.setdefault(round(s['bbox'][1],1),[]).append(s)
tag_shift={}
for row in row_groups.values():
    for shift in range(0,math.ceil(newsize*1.5)+1):
        boxes=[fitz.Rect(s['bbox'][0],s['bbox'][1]-shift,s['bbox'][0]+(s['bbox'][2]-s['bbox'][0])*newsize/12,s['bbox'][1]-shift+(s['bbox'][3]-s['bbox'][1])*newsize/12) for s in row]
        if all(box.y0>=2 and all((box & fitz.Rect(t['bbox'])).get_area()<=.1 for t in body) for box in boxes):
            for s in row:tag_shift[s['text']]=shift
            break
    else:raise AssertionError('No collision-free shared label gutter for row '+str([s['text'] for s in row]))
fonts=reader.pages[0]['/Resources']['/Font'];updated=[]
text=re.compile(rb'BT\s+(?P<s>'+N+rb')\s+0\s+0\s+-(?P=s)\s+(?P<x>'+N+rb')\s+(?P<y>'+N+rb')\s+Tm\s+/(?P<font>\S+)\s+1\s+Tf\s+\((?P<tag>[A-Z])\)\s+Tj\s+ET')
def enlarge(m):
    label=m['tag'].decode();size=float(m['s'])
    if label not in tagmap or abs(size-12)>.02:return m[0]
    font=fonts['/'+m['font'].decode()].get_object().get('/BaseFont','')
    if 'Arial-Bold' not in font:return m[0]
    s=tagmap[label];x,y=float(m['x']),float(m['y'])
    assert abs(x-s['origin'][0])<.05 and abs(y-s['origin'][1])<.05
    ascent=(s['origin'][1]-s['bbox'][1])/size
    new_y=y+ascent*(newsize-size)-tag_shift[label]
    updated.append(label)
    return (f'BT\n{newsize:.6f} 0 0 -{newsize:.6f} {x:.6f} {new_y:.6f} Tm\n/'+m['font'].decode()+' 1 Tf\n('+label+') Tj\nET').encode()
final=text.sub(enlarge,clean)
# Earlier Quartz files use upright PDF coordinates and share the title's BT block.
upright=re.compile(rb'(?P<s>'+N+rb')\s+0\s+0\s+(?P=s)\s+(?P<x>'+N+rb')\s+(?P<y>'+N+rb')\s+Tm\s*\((?P<tag>[A-Z])\)\s*Tj')
def enlarge_upright(m):
    label=m['tag'].decode();size=float(m['s'])
    if label not in tagmap or abs(size-12)>.02:return m[0]
    s=tagmap[label];x,y=float(m['x']),float(m['y'])
    if abs(x-s['origin'][0])>.05 or abs(H-y-s['origin'][1])>.05:return m[0]
    ascent=(s['origin'][1]-s['bbox'][1])/size
    new_y=y-ascent*(newsize-size)+tag_shift[label]
    updated.append(label)
    # Give each letter its own text object instead of sharing the title's BT/ET.
    font_matches=list(re.finditer(rb'/(\S+)\s+('+N+rb')\s+Tf',final[:m.start()]))
    assert font_matches
    font_name=font_matches[-1][1].decode();font_size=font_matches[-1][2].decode()
    return f'ET\nBT\n/{font_name} {font_size} Tf\n{newsize:.6f} 0 0 {newsize:.6f} {x:.6f} {new_y:.6f} Tm\n({label})Tj'.encode()
final=upright.sub(enlarge_upright,final)
assert set(updated)==set(tagmap) and len(updated)==len(tagmap),(updated,list(tagmap))
save(final,output);result=fitz.open(output);newspans=spans(result[0])
newtags=[s for s in newspans if s['text'] in tagmap and 'Arial-Bold' in s['font'] and abs(s['size']-newsize)<.02]
assert len(newtags)==len(tags)
for s in newtags:
    old=tagmap[s['text']]
    assert abs(s['bbox'][0]-old['bbox'][0])<.03 and abs(s['bbox'][1]-(old['bbox'][1]-tag_shift[s['text']]))<.03
def non_tag_records(items,tag_size):
    return Counter((s['text'],s['font'],round(s['size'],4),tuple(round(v,4) for v in s['origin'])) for s in items if not(s['text'] in tagmap and 'Arial-Bold' in s['font'] and abs(s['size']-tag_size)<.02))
assert non_tag_records(oldspans,12)==non_tag_records(newspans,newsize),'Non-tag text changed'
# Only the enlarged letters may change pixels; data and all other elements stay aligned.
allowed=[fitz.Rect(s['bbox'])+(-1,-1,1,1) for s in tags+newtags]
for scale in [2,4]:
    x=original[0].get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=True)
    y=result[0].get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=True)
    aa=np.frombuffer(x.samples,dtype=np.uint8).reshape(x.height,x.width,4)
    bb=np.frombuffer(y.samples,dtype=np.uint8).reshape(y.height,y.width,4)
    changed=np.any(aa!=bb,axis=2)
    for box in allowed:
        x0,y0,x1,y1=box*fitz.Matrix(scale,scale)
        changed[max(0,math.floor(y0)):min(x.height,math.ceil(y1)),max(0,math.floor(x0)):min(x.width,math.ceil(x1))]=False
    assert not changed.any(), 'Rendering changed outside panel-letter boxes'
    checks.append({'dpi':72*scale,'all_non_tag_pixels_identical':True})
collisions=[]
for s in newtags:
    box=fitz.Rect(s['bbox'])
    for t in newspans:
        if t in newtags:continue
        intersection=box & fitz.Rect(t['bbox'])
        if not intersection.is_empty and intersection.get_area()>.2:collisions.append({'tag':s['text'],'text':t['text']})
assert not collisions,collisions
report={'source':str(source),'output':str(output),'source_device':reader.metadata.get('/Producer'),'reference_width_pt':a.reference_width_pt,'reference_panel_pt':12,'page_size_pt':[W,H],'full_page_clips_removed':clips_removed,'oversized_backgrounds_fixed':backgrounds_fixed,'tag_count':len(tags),'old_tag_size_pt':12,'new_tag_size_pt':newsize,'tags':updated,'tag_left_anchors_preserved':True,'tag_row_alignment_preserved':True,'tag_row_upward_adjustment_pt':tag_shift,'non_tag_text_positions_unchanged':True,'collisions':collisions,'checks':checks}
output.with_suffix('.editability-check.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report),flush=True)
