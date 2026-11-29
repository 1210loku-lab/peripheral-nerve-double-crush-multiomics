#!/usr/bin/env python3
"""Stage-0 only: deterministic flat SVG in memory -> 2560×1440 PNG.

No SVG/PPTX reconstruction artifacts are emitted. Requires Pillow and rsvg-convert.
Arial font metrics check every text line for overflow, clipping and text collisions.
Source evidence is bound in the adjacent Stage0_schematics_QA.json receipt.
"""
from pathlib import Path
import csv
import hashlib
import html
import json
import math
import re
import shutil
import subprocess
from PIL import Image, ImageFont

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/figures'
FONT = Path('/System/Library/Fonts/Supplemental')
BLUE, RED, AMBER, INK = '#2471A3', '#C0392B', '#D68910', '#34495E'
PALE, ROSE, ICE = '#F4F6F9', '#FDEDEC', '#EBF5FB'
GENES = set('TGFB2 TGFBR2 PXDN AKR1C2 DOCK6 PLOD1 MTHFR TGFBI CD109 ETS1 TRIO CNR1 CTSS CTSB FXYD6 CLCN2 PDK4 GAMT NEK6'.split())
SOURCES = [
    'records/claim-evidence-ledger.csv', 'records/argon-95plus-rubric-audit.md',
    'results/phase2_strengthening/Barrier_to_Schwann_LR_crosstalk.csv',
    'results/phase2_strengthening/Argon_Check1_VirtualKD_CLR_and_WithinCase.csv',
    'results/phase2_strengthening/Argon_Check2_TGFB2_TGFBR2_unilateral_and_Essen.csv',
    'results/phase2_strengthening/Schwann_4state_trajectory_45gene_scores.csv',
    'results/phase2_pillar2/Pillar2_24cluster_GWAS_enrichment_LENGTH_CORRECTED.csv',
    'results/phase2_pillar2/Pillar2_GTEx_TibialNerve_coloc.csv',
    'results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_UP.csv',
    'results/g3_pillar1_GSE285983/Schwann_x_Compression_Concordant_DN.csv',
]


def rows(rel):
    with (ROOT / rel).open() as f:
        return list(csv.DictReader(f))


def verify_evidence():
    # Frozen results are read, never rerun or modified.
    lr = rows(SOURCES[2])
    sig = [r for r in lr if float(r['bh_q']) < .05]
    assert len(sig) == 1 and sig[0]['pair'] == 'TGFB2 -> TGFBR2'
    assert round(float(sig[0]['bh_q']), 4) == .0204
    kd = {r['gene']: float(r['q_within']) for r in rows(SOURCES[3])}
    assert round(kd['PLOD1'], 3) == .028
    assert round(kd['DOCK6'], 3) == .037
    assert round(kd['NEK6'], 2) == .74
    up, dn = rows(SOURCES[8]), rows(SOURCES[9])
    assert len(up) == 30 and len(dn) == 15
    assert set('TGFBI CD109 ETS1 TRIO CNR1 CTSS CTSB'.split()) <= {r['gene'] for r in up}
    assert set('FXYD6 CLCN2 PDK4 GAMT'.split()) <= {r['gene'] for r in dn}


class Canvas:
    def __init__(self, title, subtitle):
        self.parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="2560" height="1440" viewBox="0 0 2560 1440">', '<rect width="2560" height="1440" fill="#FFFFFF"/>']
        self.bounds = []
        self.text(64, 98, title, 53, bold=True, width=2432)
        self.text(66, 148, subtitle, 27, width=2430)
        self.line(64, 179, 2496, 179, '#D9E0E7', 2)

    def rect(self, x, y, w, h, fill=PALE, stroke='#D9E0E7', radius=16):
        self.parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')

    def ellipse(self, x, y, rx, ry, fill, stroke=BLUE, sw=3):
        self.parts.append(f'<ellipse cx="{x}" cy="{y}" rx="{rx}" ry="{ry}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

    def line(self, x1, y1, x2, y2, color=INK, sw=3, dashed=False):
        dash = ' stroke-dasharray="9 8"' if dashed else ''
        self.parts.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{sw}"{dash}/>')

    def arrow(self, x1, y1, x2, y2, color=INK, candidate=True):
        short = math.hypot(x2-x1, y2-y1) < 50
        if short and candidate:
            self.parts.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="2" stroke-dasharray="3 3"/>')
        else:
            self.line(x1, y1, x2, y2, color, 3, candidate)
        a = math.atan2(y2-y1, x2-x1)
        tip, half = (6, 4) if short and candidate else (14, 7)
        pts = [(x2, y2)] + [(x2-tip*math.cos(a)+s*half*math.sin(a), y2-tip*math.sin(a)-s*half*math.cos(a)) for s in [-1, 1]]
        self.parts.append('<polygon points="'+' '.join(f'{x},{y}' for x,y in pts)+f'" fill="{color}"/>')

    def text(self, x, y, s, size=27, color=INK, bold=False, width=None, genes=True):
        # Baseline coordinates. Each styled run is measured with actual Arial TTF.
        chunks = re.split(r'\b('+'|'.join(sorted(GENES))+r')\b', s) if genes else [s]
        total = 0
        rendered = []
        for chunk in chunks:
            italic = genes and chunk in GENES
            name = 'Arial'+(' Bold' if bold else '')+(' Italic' if italic else '')+'.ttf'
            font = ImageFont.truetype(str(FONT/name), size)
            total += font.getlength(chunk)
            rendered.append(f'<tspan font-style="{"italic" if italic else "normal"}">{html.escape(chunk)}</tspan>')
        assert width is None or total <= width, f'Overflow ({total:.1f}>{width}): {s}'
        box = (x-1, y-size, x+total+2, y+size*.23, s)
        assert box[0] >= 0 and box[1] >= 0 and box[2] <= 2560 and box[3] <= 1440, box
        self.bounds.append(box)
        self.parts.append(f'<text xml:space="preserve" x="{x}" y="{y}" font-family="Arial" font-size="{size}" font-weight="{"bold" if bold else "normal"}" fill="{color}">'+''.join(rendered)+'</text>')

    def lines(self, x, y, texts, size=27, gap=40, width=None, color=INK):
        for i, s in enumerate(texts):
            self.text(x, y+i*gap, s, size, color, width=width)

    def card(self, x, y, w, h, title, lines, fill=PALE, accent=BLUE, size=27, gap=41):
        self.rect(x, y, w, h, fill)
        self.text(x+24, y+44, title, 29, accent, True, w-48)
        self.lines(x+24, y+91, lines, size, gap, w-48)

    def header(self, x, w, stage, title, color):
        self.rect(x, 208, w, 92, '#FFFFFF', '#FFFFFF')
        self.text(x, 232, stage, 24, color, True, w)
        self.text(x, 276, title, 32, INK, True, w)
        self.line(x, 298, x+w, 298, color, 4)

    def save(self, name):
        collisions = []
        for i, a in enumerate(self.bounds):
            for b in self.bounds[i+1:]:
                if min(a[2],b[2]) > max(a[0],b[0]) and min(a[3],b[3]) > max(a[1],b[1]):
                    collisions.append((a[4], b[4]))
        assert not collisions, collisions
        svg = '\n'.join(self.parts+['</svg>'])
        assert 'Helvetica' not in svg and '<marker' not in svg
        dest = OUT/name
        subprocess.run([shutil.which('rsvg-convert'), '-o', str(dest)], input=svg.encode(), check=True)
        with Image.open(dest) as im:
            assert im.size == (2560,1440)
            assert im.convert('RGB').getpixel((0,0)) == (255,255,255)
        return {'path':str(dest), 'pixels':[2560,1440], 'text_lines':len(self.bounds), 'text_collisions':0,
                'text_overflow':0, 'svg_sha256':hashlib.sha256(svg.encode()).hexdigest(),
                'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}


def mechanism():
    c = Canvas('A cross-compartment model of double-crush susceptibility',
               'Human peripheral nerve  |  Genetic enrichment, inferred signaling and convergent Schwann pathology')
    c.header(64, 770, 'STAGE 1', 'Barrier genetic susceptibility', BLUE)
    c.header(878, 740, 'STAGE 2', 'Cross-compartment bridge', AMBER)
    c.header(1662, 834, 'STAGES 3–4', 'Schwann state & Core45 collapse', RED)
    # Flat fascicle section: ring, myelinated axons, separate Remak bundle and vessel.
    c.ellipse(292, 500, 204, 162, ICE)
    c.ellipse(292, 500, 180, 138, '#FFFFFF', BLUE, 2)
    c.ellipse(292, 500, 166, 126, '#FFFFFF', '#C5D8E6', 2)
    for x,y in [(215,450),(300,430),(245,535)]:
        c.ellipse(x,y,32,32,ICE,BLUE,5)
        c.ellipse(x,y,22,22,'#FFFFFF',BLUE,2)
        c.ellipse(x,y,10,10,'#F8E4BE',AMBER,2)
    c.ellipse(345,548,45,32,'#F2F0F7','#7C6B93',2)
    for x,y in [(326,541),(350,538),(338,560),(365,556)]:
        c.ellipse(x,y,6,6,'#F8E4BE',AMBER,1)
    c.ellipse(383,464,36,23,ROSE,RED,5)
    c.ellipse(383,464,24,12,'#FFFFFF',RED,2)
    # Leader lines terminate outside labels; all are noncausal annotation lines.
    for x1,y1,x2,y2 in [(456,400,525,362),(418,464,525,454),(320,430,525,546),(385,557,525,620)]:
        c.line(x1,y1,x2,y2,'#93A2AF',2)
    c.text(540,365,'Perineurium',27,bold=True,width=290)
    c.text(540,403,'periC1–3',25,width=290)
    c.text(540,457,'Microvessels',27,bold=True,width=290)
    c.text(540,495,'venEC / endoC',25,width=290)
    c.text(540,549,'mySC + axons',27,bold=True,width=290)
    c.text(540,623,'Remak nmSC',27,bold=True,width=290)
    c.text(128,705,'Endoneurium: myelinated and unmyelinated fibers',25,width=705)
    c.card(64,746,770,220,'CTS genetic enrichment · FinnGen R12',[
        'Non-MHC, SNP-decile / length-matched EWCE',
        'periC2 Z=+3.83; damageSC Z=+3.00',
        'periC1/3 and venEC also enriched; all q≤0.019'],ICE,size=26)
    c.card(64,990,770,150,'CTS GWS ligand candidate',[
        'TGFB2: compression log2FC > +1.5'],ROSE,RED)
    c.card(64,1164,770,152,'GTEx v8 tibial nerve · coloc PP.H4',[
        'CTS: PXDN 0.884 · AKR1C2 0.936 · DOCK6 0.808',
        'DPN: PLOD1 0.983 (endoC) · MTHFR 0.974'],ICE,size=25,gap=37)
    # Inferred protein signaling: upright typography.
    c.rect(906,353,230,157,ICE)
    c.text(930,394,'Barrier /',28,bold=True,width=190)
    c.text(930,433,'perineurial',28,bold=True,width=190)
    c.text(930,479,'TGFB2',30,BLUE,True,190,genes=False)
    c.rect(1360,353,230,157,ROSE)
    c.text(1384,406,'Schwann',28,bold=True,width=190)
    c.text(1384,468,'TGFBR2',30,RED,True,190,genes=False)
    c.arrow(1147,446,1346,446,AMBER)
    c.text(1160,397,'Candidate',24,AMBER,width=190)
    c.text(920,563,'Sole BH-significant ligand–receptor axis',29,bold=True,width=685)
    c.text(920,610,'q=0.0204  |  Essen p=0.0029',29,width=685)
    c.card(878,674,740,227,'Unilateral expression audit',[
        'Schwann TGFBR2: +1.56 log2CPM',
        'p=0.000818 · receptor sensitization',
        'Barrier TGFB2: mild rise, p=0.19'],ROSE,RED)
    c.card(878,925,740,190,'Donor-level pathology association',[
        'LR score vs 45-gene Schwann score',
        'ρ=+0.428; p=0.0088'],ICE)
    c.card(878,1139,740,177,'Interpretation',[
        'Suggests a cross-compartment bridge;',
        'physical signaling remains a candidate.'],PALE,AMBER,size=26)
    # States are not lineage-traced: only dashed transitions.
    for x,w,label,score,fill in [(1662,224,'mySC','−4.57 → −2.75',ICE),(1927,192,'damageSC','+0.51',ROSE),(2160,174,'repairSC','+0.90','#FEF5E7')]:
        c.rect(x,347,w,130,fill)
        c.text(x+15,393,label,27,bold=True,width=w-25)
        c.text(x+15,445,score,25,width=w-25)
    c.arrow(1894,414,1916,414,RED)
    c.arrow(2127,414,2150,414,RED)
    c.line(2352,335,2352,512,INK,2,True)
    c.text(2370,394,'nmSC',25,bold=True,width=126)
    c.text(2370,439,'Remak',24,width=126)
    c.text(1678,525,'Net45 expression: mySC CTRL → PNP; other states PNP',25,width=812)
    c.text(1678,569,'Candidate de-differentiation; nmSC independent reference',25,width=812)
    c.card(1662,612,834,230,'45 concordant genes · selected members',[
        '30 Up: TGFBI, CD109, ETS1, TRIO,',
        'CNR1, CTSS, CTSB',
        '15 Down: FXYD6, CLCN2, PDK4, GAMT'],PALE,size=28)
    c.card(1662,866,834,185,'Pathway convergence',[
        'Up: TGF-β / ECM / EMT / SASP',
        'Down: myelin / lipid / axon ion transport'],ROSE,RED,size=28)
    c.card(1662,1075,834,241,'Composition robustness & candidate anchors',[
        '91.1% (41/45) retain sign after CLR; VIF=1.99',
        'Within-PNP LOO: Core45 hubs + zero-overlap',
        'PLOD1 q=0.028; DOCK6 q=0.037'],ICE,size=27)
    c.line(64,1350,2496,1350,'#D9E0E7',2)
    c.arrow(66,1390,124,1390,INK)
    c.text(141,1399,'Dashed: candidate links / inferred state ordering',24,width=680)
    c.text(920,1399,'Observational synthesis; same-nerve 2×2 double-crush interaction was not tested.',24,width=1570)
    return c.save('GA_DoubleCrush_Mechanism_v1.png')


def workflow():
    c = Canvas('Study design & anti-confounding workflow',
               'Human multi-omics discovery  |  Prespecified null retention  |  Donor-level inference  |  Candidate synthesis')
    c.header(64,650,'01 · DISCOVERY & G3','Inputs and retained nulls',BLUE)
    c.header(772,1000,'02 · DUAL-PILLAR ENGINE','Compartment and genetic convergence',AMBER)
    c.header(1830,666,'03 · SYNTHESIS','Sensitivity & review gates',RED)
    c.card(64,330,650,305,'Multi-omics discovery inputs',[
        'GSE250152 · chronic compression, n=33',
        'GSE285983 · 37 human sural nerves',
        '365,708 nuclei · 24 cell clusters',
        'FinnGen R12 · CTS & DPN GWAS',
        'GTEx v8 · tibial nerve, n=532'],ICE,size=26,gap=43)
    c.card(64,684,650,627,'Negative-control / G3 filtering funnel',[
        'Three abandoned discovery arms retained:',
        'GSE148059 · dmfd_class: 0 DEGs',
        'GSE302658 · blood RCT: 0 DEGs',
        'GSE266026 · whole-nerve pseudobulk',
        'ρ=−0.013; p=0.571',
        '',
        'DPN non-MHC length-matched EWCE',
        'Null: q=0.71',
        '',
        'NEK6 · within-PNP LOO null: q=0.74',
        'Excluded from prioritized genetic anchors'],PALE,INK,size=25,gap=44)
    # Solid arrows describe observed data processing, not biological causation.
    c.arrow(721,480,758,480,BLUE,candidate=False)
    c.card(772,330,1000,420,'Pillar 1 · Compartment-specific convergence',[
        'Compression bulk RNA-seq × sural-nerve snRNA-seq',
        'Donor-level pseudobulk and concordant Schwann programs',
        'BayesPrism deconvolution',
        'Gate 3C · CLR composition adjustment, VIF=1.99',
        '41/45 genes retain direction (91.1%)',
        '8-signature / Hallmark / Reactome consensus'],ICE,size=28,gap=47)
    c.card(772,790,1000,347,'Pillar 2 · Cell-type genetic susceptibility',[
        'FinnGen R12 · CTS and DPN analyzed separately',
        'Non-MHC, SNP-decile / gene-length-matched EWCE',
        '24 clusters · 2,000 matched permutations',
        'GTEx tibial nerve cis-eQTL · coloc.abf',
        'Regional GWAS × eQTL mirror plots'], '#FEF5E7',AMBER,size=28,gap=47)
    c.rect(772,1177,1000,134,PALE)
    c.text(797,1225,'Convergence ≠ direct same-nerve interaction',29,bold=True,width=947)
    c.text(797,1275,'Cross-sectional evidence prioritizes compartments and candidate genes.',27,width=947)
    c.arrow(1781,480,1816,480,BLUE,candidate=False)
    c.card(1830,330,666,423,'Anti-confounding gates',[
        'Sex sensitivity: ρ=0.894',
        'Essen single-center: ρ=+0.637',
        'Unilateral TGFB2 / TGFBR2 audit',
        'Within-PNP LOO virtual KD, n=33',
        'Expression coupling; no perturbation'],PALE,RED,size=26,gap=54)
    c.arrow(2163,766,2163,799,INK,candidate=False)
    c.card(1830,814,666,230,'Mechanistic synthesis',[
        'Barrier susceptibility',
        'Candidate LR bridge',
        'mySC states + 45-gene program'],ROSE,RED,size=28)
    c.arrow(2163,1057,2163,1090,INK,candidate=False)
    c.card(1830,1105,666,206,'Independent review',[
        '6 Main Figures / 34 Panels',
        'Frozen evidence; candidate model'],ICE,BLUE,size=28,gap=46)
    c.line(64,1350,2496,1350,'#D9E0E7',2)
    c.arrow(66,1390,124,1390,INK,candidate=False)
    c.text(141,1399,'Solid: completed analytical workflow',24,width=550)
    c.text(787,1399,'Null results are retained; LOO and colocalization prioritize candidates for functional validation.',24,width=1700)
    return c.save('FigS1_Study_Workflow_v1.png')


if __name__ == '__main__':
    verify_evidence()
    OUT.mkdir(parents=True, exist_ok=True)
    result = {'stage':0, 'renderer':'rsvg-convert', 'font':'Arial',
              'scope':'PNG only; no Stage 1–4 rebuild',
              'sources':{str(ROOT/p):hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in SOURCES},
              'outputs':[mechanism(), workflow()]}
    receipt = ROOT/'records/Stage0_schematics_QA.json'
    receipt.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result['outputs'], indent=2))
