#!/usr/bin/env python3
"""Task card R5/R6 — patch Supplementary_Figure_S1.pdf (Scheme 1) to the HMG genetics-first state.

Two surgical edits on the author workflow artwork, no statistical recomputation:

  (a) bottom-bar QC cell:  "(n=21; S29 QC n=36)"  ->  "(n=21; Receiver QC n=36)"
      The stale "S29" sample id is *redacted* out of the PDF text layer (not merely
      overpainted), so no downstream text extraction can recover it.
      R6: the QC header "Within-Donor Paired QC" overlaps the "(n=21; ...)" line by
      ~5.4 pt, so redacting only the second line clipped the first. Both lines are now
      located, the *union* of their bboxes is redacted in one pass, painted with the
      sampled bar background, and both lines are redrawn in Arial Bold at their exact
      original baselines.
  (b) bottom-right "Integrated analytical outputs" card row: the 6 stale MN-era cards
      (Fig. 1..Fig. 6 + their labels) are redacted and replaced by 7 evenly spaced
      Genetics-First cards (Fig. 1..Fig. 7) with the frozen HMG figure content.
      R6: each card's icon region carries a real transparent-background panel
      thumbnail rendered from submission_HMG_20261206/Figures/Figure_{1..7}.pdf
      (300 DPI, alpha=True, tight crop to one iconic panel per figure), also saved
      under records/final-route-20261206/s1_thumbnails/ for provenance.

Idempotency / provenance
  * `Figure_S1_Workflow.ai` (project root) is the authoritative artwork but is NEVER
    opened for writing; its SHA-256 is recorded before and after and asserted equal.
  * The script works from a pristine *baseline snapshot* of the exported PDF
    (`records/final-route-20261206/Supplementary_Figure_S1.pre_R5_baseline.pdf`). The first
    run snapshots the then-current export; every later run re-patches from that
    snapshot and rewrites the output, so re-running is byte-stable and never patches
    an already-patched file twice.
  * All coordinates are located at runtime via `page.search_for()` / text-dict spans;
    nothing is hard-coded to one page size. Background tints are sampled from the
    rendered page, falling back to #F3F3F3 (bar) / #EAF7F7 (teal container).

Outputs
  submission_HMG_20261206/Figures/Supplementary_Figure_S1.pdf   (patched)
  submission_HMG_20261206/Figures/Supplementary_Figure_S1.png    (300 DPI, pdftoppm)
  records/final-route-20261206/s1_thumbnails/fig{1..7}_thumb.png      (provenance thumbnails)
  records/final-route-20261206/s1-patch-R5-audit.json                (geometry + checks)

Run:  python3 scripts/49c_patch_supp_fig_s1.py
Afterwards re-run scripts/49b_build_hmg_supp_pdf.py so the combined
Supplementary_Figures_S1_S4.pdf re-embeds the patched S1 page.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import shutil
import statistics
import subprocess
import sys

import fitz

PROJ = Path(__file__).resolve().parents[1]
FIG_DIR = PROJ / "submission_HMG_20261206" / "Figures"
OUT_PDF = FIG_DIR / "Supplementary_Figure_S1.pdf"
OUT_PNG = FIG_DIR / "Supplementary_Figure_S1.png"
AI_SOURCE = PROJ / "Figure_S1_Workflow.ai"
BASE_DIR = PROJ / "records" / "final-route-20261206"
BASELINE = BASE_DIR / "Supplementary_Figure_S1.pre_R5_baseline.pdf"
AUDIT = BASE_DIR / "s1-patch-R5-audit.json"
THUMB_DIR = BASE_DIR / "s1_thumbnails"
SCRATCH = PROJ / ".scratch_r5_s1_patch"
PDFTOPPM = "/opt/homebrew/bin/pdftoppm"

ARIAL_REG = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
ARIAL_BOLD = Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf")

# ---------------------------------------------------------------- target content
BAR_OLD_TOKEN = "S29"           # redacted from the text layer
BAR_NEW_WORD = "Receiver"       # "(n=21; S29 QC n=36)" -> "(n=21; Receiver QC n=36)"
BAR_QC_HEAD = "Within-Donor Paired QC"   # header line above the QC count (R6 union redaction)

# R6: real transparent panel thumbnails — normalized (x0, y0, x1, y1) crop of the iconic
# panel inside each frozen HMG figure PDF (submission_HMG_20261206/Figures/Figure_n.pdf).
FIG_CROPS = {
    1: (0.04, 0.05, 0.49, 0.30),   # Figure_1 panel a
    2: (0.06, 0.06, 0.48, 0.47),   # Figure_2 panel a
    3: (0.08, 0.57, 0.36, 0.90),   # Figure_3 panel d
    4: (0.67, 0.06, 0.98, 0.46),   # Figure_4 panel c
    5: (0.37, 0.06, 0.60, 0.54),   # Figure_5 panel b
    6: (0.03, 0.07, 0.33, 0.42),   # Figure_6 panel a
    7: (0.02, 0.10, 0.32, 0.88),   # Figure_7 panel a
}

CARDS = [
    ("Fig. 1", "SMR, novelty & cell enrichment"),
    ("Fig. 2", "96-gene coloc & direction"),
    ("Fig. 3", "Compartment convergence"),
    ("Fig. 4", "Composition & CLR Schwann"),
    ("Fig. 5", "Shared 45-gene program"),
    ("Fig. 6", "Schwann states & TGFBR2"),
    ("Fig. 7", "Annotation & mouse injury"),
]
OLD_CARD_COUNT = 6
TITLE_TEXT = "Integrated analytical outputs"
BAR_ANCHOR = "Additional cohort screening"   # leftmost cell of the bottom bar

FALLBACK_BAR_BG = (0xF3 / 255, 0xF3 / 255, 0xF3 / 255)
FALLBACK_ROW_BG = (0xEA / 255, 0xF7 / 255, 0xF7 / 255)
INK = (0x1A / 255, 0x1A / 255, 0x1A / 255)
CARD_FILL = (1.0, 1.0, 1.0)
CARD_BORDER = (0x7A / 255, 0xC1 / 255, 0xBD / 255)   # subtle teal


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# -------------------------------------------------------------------- text helpers
def text_lines(page):
    """Every text line as (joined_text, bbox, spans); inter-span gaps keep their spaces."""
    out = []
    for blk in page.get_text("dict")["blocks"]:
        for ln in blk.get("lines", []):
            spans = ln.get("spans", [])
            if not spans:
                continue
            buf = ""
            for i, sp in enumerate(spans):
                if i:
                    gap = sp["bbox"][0] - spans[i - 1]["bbox"][2]
                    if gap > 0.35 * max(1.0, sp["size"] * 0.28):
                        buf += " "
                buf += sp["text"]
            out.append({
                "text": buf,
                "bbox": fitz.Rect(ln["bbox"]),
                "spans": spans,
                "origin": fitz.Point(spans[0]["origin"]),
                "size": max(sp["size"] for sp in spans),
                "bold": any(re.search(r"bold|bd\b", sp["font"], re.I) for sp in spans),
            })
    return out


def one_hit(page, needle, clip=None, label=""):
    hits = page.search_for(needle, clip=clip) if clip else page.search_for(needle)
    hits = [h for h in hits if not h.is_empty]
    if len(hits) != 1:
        raise SystemExit(f"[49c] expected exactly 1 hit for {needle!r} ({label}), got {len(hits)}")
    return hits[0]


# --------------------------------------------------------------------- colour sampling
class Sampler:
    """Median colour sampled from a rendered raster of the page."""

    def __init__(self, page, scale=3):
        self.page = page
        self.scale = scale
        self.rect = page.rect
        self.pix = page.get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False)

    def at(self, x, y):
        px = min(max(int((x - self.rect.x0) * self.scale), 0), self.pix.width - 1)
        py = min(max(int((y - self.rect.y0) * self.scale), 0), self.pix.height - 1)
        return self.pix.pixel(px, py)

    def around(self, rect, offsets=((6, 0), (-6, 0), (0, -6), (0, 6), (6, 6), (-6, -6), (6, -6), (-6, 6))):
        cols = []
        for dx, dy in offsets:
            x, y = rect.x0 + dx if dx < 0 else rect.x1 + dx, rect.y0 + dy if dy < 0 else rect.y1 + dy
            r, g, b = self.at(x, y)
            cols.append((r, g, b))
        return tuple(statistics.median(c[i] for c in cols) / 255.0 for i in range(3))


# ------------------------------------------------------------------------- fonts
def load_font(bold: bool) -> fitz.Font:
    path = ARIAL_BOLD if bold else ARIAL_REG
    if path.exists():
        try:
            return fitz.Font(fontfile=str(path))
        except Exception as exc:  # pragma: no cover - defensive
            print(f"[49c] WARN cannot load {path}: {exc}")
    return fitz.Font("hebo" if bold else "helv")   # base-14 fallback (visually ~Arial)


class Inker:
    """Inserts Arial text onto the page using embedded Arial TTF fonts."""

    def __init__(self, page):
        self.page = page
        self.fonts = {False: load_font(False), True: load_font(True)}
        self.fontnames = {
            False: "ArialRegPost" if ARIAL_REG.exists() else "helv",
            True: "ArialBoldPost" if ARIAL_BOLD.exists() else "hebo",
        }

    def width(self, text, size, bold):
        return self.fonts[bold].text_length(text, fontsize=size)

    def text(self, x, y, s, size, bold=False, color=INK):
        fpath = ARIAL_BOLD if bold else ARIAL_REG
        kw = {"fontfile": str(fpath)} if fpath.exists() else {}
        self.page.insert_text(
            fitz.Point(x, y), s,
            fontname=self.fontnames[bold], fontsize=size, color=color, overlay=True, **kw
        )

    def center(self, cx, y, s, size, bold=False, color=INK):
        self.text(cx - self.width(s, size, bold) / 2.0, y, s, size, bold, color)

    def flush(self):
        pass


# ------------------------------------------------------------------- layout helpers
def wrap_two_lines(text, font, size, max_w):
    words = text.split()
    if len(words) == 1:
        return [text, ""]
    best = None
    for i in range(1, len(words)):
        a, b = " ".join(words[:i]), " ".join(words[i:])
        w = max(font.text_length(a, fontsize=size), font.text_length(b, fontsize=size))
        if best is None or w < best[0]:
            best = (w, [a, b])
    return best[1]


def fit_two_lines(text, font, max_w, max_h_lines, start_size, min_size=4.2):
    size = start_size
    lines = wrap_two_lines(text, font, size, max_w)
    while size > min_size:
        lines = wrap_two_lines(text, font, size, max_w)
        widest = max(font.text_length(l, fontsize=size) for l in lines if l)
        if widest <= max_w and 2 * size * 1.18 <= max_h_lines:
            return lines, size
        size -= 0.25
    lines = wrap_two_lines(text, font, size, max_w)
    if max(font.text_length(l, fontsize=size) for l in lines if l) > max_w:
        raise SystemExit(f"[49c] label {text!r} does not fit the card at {size}pt")
    return lines, size


def find_old_card_rects(page, headers, row_bottom):
    """Exact old card boxes from the vector art; fall back to header pitch geometry."""
    boxes = []
    try:
        drawings = page.get_drawings()
    except Exception:
        drawings = []
    for h in headers:
        cands = []
        for d in drawings:
            r = d["rect"]
            if not (25 <= r.width <= 260 and 30 <= r.height <= 320):
                continue
            if r.x0 - 4 <= h["rect"].x0 and r.x1 + 4 >= h["rect"].x1 \
               and r.y0 - 4 <= h["rect"].y0 and r.y1 + 6 >= h["rect"].y1 - 4 \
               and r.y1 <= row_bottom + 6:
                area = r.get_area()
                cands.append((area, r))
        if cands:
            boxes.append(min(cands, key=lambda t: t[0])[1])   # tightest enclosing box
    if len(boxes) == len(headers):
        return boxes

    # Fallback: even pitch derived from the header positions.
    xs = sorted(h["rect"].x0 for h in headers)
    pitch = statistics.median(b - a for a, b in zip(xs, xs[1:])) if len(xs) > 1 else 90.0
    ys0 = min(h["rect"].y0 for h in headers)
    ys1 = max(h["rect"].y1 for h in headers)
    boxes = []
    for x in xs:
        x0 = x - 0.16 * pitch
        boxes.append(fitz.Rect(x0, ys0 - 0.10 * pitch, x0 + 0.86 * pitch, min(row_bottom, ys1 + 0.55 * pitch)))
    return boxes


# ---------------------------------------------------------------- panel thumbnails
def render_panel_thumbnails():
    """R6: render the 7 iconic panel crops from the frozen HMG figure PDFs as
    transparent-background PNGs (300 DPI, alpha=True). Returns {fig_n: png_bytes}
    and writes the same bytes to records/final-route-20261206/s1_thumbnails/ for provenance."""
    thumbs = {}
    THUMB_DIR.mkdir(parents=True, exist_ok=True)
    for n, (fx0, fy0, fx1, fy1) in FIG_CROPS.items():
        fig_pdf = FIG_DIR / f"Figure_{n}.pdf"
        if not fig_pdf.exists():
            raise SystemExit(f"[49c] thumbnail source missing: {fig_pdf}")
        fdoc = fitz.open(str(fig_pdf))
        try:
            fpage = fdoc[0]
            pr = fpage.rect
            clip = fitz.Rect(pr.x0 + fx0 * pr.width, pr.y0 + fy0 * pr.height,
                             pr.x0 + fx1 * pr.width, pr.y0 + fy1 * pr.height)
            if clip.is_empty or not clip.intersects(pr):
                raise SystemExit(f"[49c] bad crop rect for Figure_{n}.pdf: {clip}")
            pix = fpage.get_pixmap(clip=clip & pr, dpi=300, alpha=True)
            png = pix.tobytes("png")
        finally:
            fdoc.close()
        (THUMB_DIR / f"fig{n}_thumb.png").write_bytes(png)
        thumbs[n] = png
    return thumbs


# ------------------------------------------------------------------------- redaction
def apply_all_redactions(page):
    kwargs = {"images": fitz.PDF_REDACT_IMAGE_NONE}
    line_art_none = getattr(fitz, "PDF_REDACT_LINE_ART_NONE", None)
    if line_art_none is not None:
        kwargs["graphics"] = line_art_none      # keep every vector path untouched
    try:
        page.apply_redactions(**kwargs)
    except TypeError:                          # older PyMuPDF without `graphics`
        page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE)


# ------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", help="explicit clean source PDF (default: baseline snapshot)")
    ap.add_argument("--refresh-baseline", action="store_true",
                    help="re-snapshot the baseline from the current output PDF")
    ap.add_argument("--skip-ai-hash", action="store_true",
                    help="skip the read-only SHA-256 guard on Figure_S1_Workflow.ai")
    args = ap.parse_args()

    if not OUT_PDF.exists():
        raise SystemExit(f"[49c] missing {OUT_PDF}")
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH.mkdir(parents=True, exist_ok=True)

    ai_hash_before = None
    if AI_SOURCE.exists() and not args.skip_ai_hash:
        ai_hash_before = sha256(AI_SOURCE)

    # ---- baseline (pristine, unpatched) --------------------------------------------
    if args.source:
        src_pdf = Path(args.source).resolve()
        if not src_pdf.exists():
            raise SystemExit(f"[49c] --source not found: {src_pdf}")
    elif args.refresh_baseline:
        src_pdf = OUT_PDF
        baseline_path = BASE_DIR / f"Supplementary_Figure_S1.pre_R5_baseline.{hashlib.sha256(OUT_PDF.read_bytes()).hexdigest()[:8]}.pdf"
        shutil.copy2(OUT_PDF, baseline_path)
    else:
        if not BASELINE.exists():
            probe = fitz.open(str(OUT_PDF))
            already = BAR_NEW_WORD in probe[0].get_text() and BAR_OLD_TOKEN not in probe[0].get_text()
            probe.close()
            if already:
                raise SystemExit("[49c] refusing to snapshot an already-patched PDF as the "
                                 "baseline; pass --source <unpatched export> or restore it first")
            shutil.copy2(OUT_PDF, BASELINE)
            print(f"[49c] baseline snapshot created: {BASELINE}")
        src_pdf = BASELINE

    doc = fitz.open(str(src_pdf))
    if doc.page_count != 1:
        raise SystemExit(f"[49c] expected a 1-page workflow PDF, got {doc.page_count}")
    page = doc[0]
    W, H = page.rect.width, page.rect.height
    ink = Inker(page)
    audit = {"source": str(src_pdf), "source_sha256": sha256(src_pdf),
             "page_size_pt": [round(W, 2), round(H, 2)],
             "ai_source": str(AI_SOURCE), "ai_read_only": True}

    # ---- locate the two regions ----------------------------------------------------
    lines = text_lines(page)
    title_rect = one_hit(page, TITLE_TEXT, label="container title")
    bar_anchor = one_hit(page, BAR_ANCHOR, label="bottom-bar anchor")
    row_bottom = bar_anchor.y0 - 3.0

    qc_lines = [l for l in lines if re.search(rf"\b{BAR_OLD_TOKEN}\b", l["text"])
                and l["bbox"].y0 > row_bottom]
    if len(qc_lines) != 1:
        raise SystemExit(f"[49c] expected 1 bottom-bar line containing {BAR_OLD_TOKEN!r}, "
                         f"got {len(qc_lines)}: {[l['text'] for l in qc_lines]}")
    qc = qc_lines[0]

    # R6: the QC header line sits ~5.4 pt above and overlaps the count line; it must be
    # redacted and redrawn together with it, otherwise the union clipping cuts the header.
    def _norm_txt(s):
        return s.replace("\xa0", " ").replace("\xad", "-")

    head_lines = [l for l in lines if _norm_txt(l["text"]).strip() == BAR_QC_HEAD
                  and l["bbox"].y0 > row_bottom - 10.0]
    if len(head_lines) != 1:
        raise SystemExit(f"[49c] expected 1 bottom-bar line {BAR_QC_HEAD!r}, "
                         f"got {len(head_lines)}: {[l['text'] for l in head_lines]}")
    qc_head = head_lines[0]
    qc_union = fitz.Rect(qc["bbox"]) | fitz.Rect(qc_head["bbox"])

    region = fitz.Rect(0.45 * W, title_rect.y1 + 2, W, row_bottom)
    headers = []
    for n in range(1, OLD_CARD_COUNT + 1):
        rect = None
        for needle in (f"Fig. {n}", f"Fig.{n}", f"Fig {n}"):
            hits = [r for r in page.search_for(needle, clip=region) if not r.is_empty]
            if hits:
                rect = min(hits, key=lambda r: r.y0)
                break
        if rect is None:
            raise SystemExit(f"[49c] stale card header 'Fig. {n}' not found in the container region")
        headers.append({"n": n, "rect": rect})
    audit["title_rect"] = list(map(round, title_rect))
    audit["qc_line"] = {"text": qc["text"], "bbox": [round(v, 2) for v in qc["bbox"]]}
    audit["qc_head_line"] = {"text": qc_head["text"],
                             "bbox": [round(v, 2) for v in qc_head["bbox"]]}
    audit["qc_union_bbox"] = [round(v, 2) for v in qc_union]
    audit["old_headers"] = {f"Fig. {h['n']}": [round(v, 2) for v in h["rect"]] for h in headers}

    sampler = Sampler(page)
    bar_bg = sampler.around(qc_union)
    bar_bg = FALLBACK_BAR_BG if sum(bar_bg) < 1.2 else bar_bg   # guard: sampled on ink/art

    # ---- (a) bottom-bar QC cell: union redaction of BOTH lines (R6) -----------------
    new_qc_text = re.sub(rf"\b{BAR_OLD_TOKEN}\b", BAR_NEW_WORD, qc["text"])
    new_head_text = _norm_txt(qc_head["text"]).strip()   # "Within-Donor Paired QC"
    qc_red = fitz.Rect(qc_union.x0 - 1.5, qc_union.y0 - 1.5,
                       qc_union.x1 + 1.5, qc_union.y1 + 1.5)
    page.add_redact_annot(qc_red, fill=False)

    # ---- (b) stale card row --------------------------------------------------------
    old_cards = find_old_card_rects(page, headers, row_bottom)
    row_union = old_cards[0]
    for r in old_cards[1:]:
        row_union |= r
    row_union = fitz.Rect(row_union.x0 - 2, row_union.y0 - 2, row_union.x1 + 2,
                          min(row_union.y1 + 2, row_bottom))
    old_widths = [r.width for r in old_cards]
    old_height = statistics.median(r.height for r in old_cards)
    old_gaps = [b.x0 - a.x1 for a, b in zip(old_cards, old_cards[1:])]
    old_gaps = [g for g in old_gaps if g > 0]
    row_bg = sampler.around(row_union)
    row_bg = FALLBACK_ROW_BG if sum(row_bg) < 1.2 else row_bg

    for r in old_cards:
        page.add_redact_annot(fitz.Rect(r.x0 - 1, r.y0 - 1, r.x1 + 1, r.y1 + 1), fill=False)
    audit["old_cards"] = {"n": len(old_cards), "row_union": [round(v, 2) for v in row_union],
                          "card_w": [round(v, 2) for v in old_widths],
                          "card_h": round(float(old_height), 2),
                          "gaps": [round(float(g), 2) for g in old_gaps]}

    apply_all_redactions(page)
    residual = page.get_text()
    if BAR_OLD_TOKEN in residual:
        raise SystemExit("[49c] 'S29' survived the text-layer redaction")

    # ---- paint + redraw (a): bar_bg over the union, both lines at original baselines
    page.draw_rect(qc_red, color=None, fill=bar_bg, width=0)
    right_limit = region.x1 - 6

    def redraw_line(line, text):
        """Redraw one redacted bottom-bar line at its exact original x-origin/baseline."""
        size, bold = line["size"], line["bold"]
        avail = right_limit - line["bbox"].x0
        while ink.width(text, size, bold) > avail and size > 0.7 * line["size"]:
            size -= 0.25
        ink.text(line["bbox"].x0, line["origin"].y, text, size, bold=bold)
        return size

    head_size = redraw_line(qc_head, new_head_text)          # line 1: Within-Donor Paired QC
    size = redraw_line(qc, new_qc_text)                       # line 2: (n=21; Receiver QC n=36)
    audit["qc_replacement"] = {
        "line1": {"old": qc_head["text"], "new": new_head_text,
                  "fontsize_pt": round(head_size, 2), "bold": bool(qc_head["bold"]),
                  "baseline": [round(v, 2) for v in qc_head["origin"]]},
        "line2": {"old": qc["text"], "new": new_qc_text,
                  "fontsize_pt": round(size, 2), "bold": bool(qc["bold"]),
                  "baseline": [round(v, 2) for v in qc["origin"]]},
        "union_redact": [round(v, 2) for v in qc_red],
        "bg_rgb01": [round(c, 3) for c in bar_bg]}

    # ---- paint + redraw (b): 7 Genetics-First cards -------------------------------
    thumbs = render_panel_thumbnails()      # R6: real transparent panel thumbnails
    page.draw_rect(row_union, color=None, fill=row_bg, width=0)
    gap = statistics.median(old_gaps) if old_gaps else 8.0
    gap = max(3.0, min(gap, row_union.width / 26.0))
    cw = (row_union.width - (len(CARDS) - 1) * gap) / len(CARDS)
    ch = min(float(old_height), row_union.height)
    y0 = row_union.y0 + (row_union.height - ch) / 2.0
    hdr_size0 = min(h["rect"].height for h in headers) * 0.92
    lbl_size0 = hdr_size0 * 0.78
    reg_font, bold_font = ink.fonts[False], ink.fonts[True]
    audit["new_cards"] = []

    for i, (head, label) in enumerate(CARDS):
        x0 = row_union.x0 + i * (cw + gap)
        card = fitz.Rect(x0, y0, x0 + cw, y0 + ch)
        page.draw_rect(card, color=CARD_BORDER, fill=CARD_FILL, width=0.6)
        pad = 2.5
        inner = card.width - 2 * pad

        hdr_size = hdr_size0
        while hdr_size > 4.0 and ink.width(head, hdr_size, True) > inner:
            hdr_size -= 0.2
        cx = card.x0 + card.width / 2.0
        hdr_base = card.y0 + pad + hdr_size * 0.86
        ink.center(cx, hdr_base, head, hdr_size, bold=True)

        lines_lbl, lbl_size = fit_two_lines(label, reg_font, inner, card.height * 0.42, lbl_size0)
        lh = lbl_size * 1.16
        base2 = card.y1 - pad - 0.5
        base1 = base2 - lh
        for txt, base in zip(lines_lbl, (base1, base2)):
            if txt:
                ink.center(cx, base, txt, lbl_size)

        icon_top = hdr_base + hdr_size * 0.30
        icon_bottom = base1 - lh * 0.75
        icon_rect = fitz.Rect(card.x0 + pad, icon_top, card.x1 - pad, icon_bottom)
        thumb = None
        if icon_rect.height >= 4.0 and icon_rect.width >= 4.0:
            n_fig = i + 1                     # CARDS order == Fig. 1..7
            page.insert_image(icon_rect, stream=thumbs[n_fig],
                              keep_proportion=True, overlay=True)
            thumb = {"png": str(THUMB_DIR / f"fig{n_fig}_thumb.png"),
                     "bytes": len(thumbs[n_fig]),
                     "crop_frac": list(FIG_CROPS[n_fig]),
                     "icon_rect": [round(v, 2) for v in icon_rect]}
        audit["new_cards"].append({
            "header": head, "label_lines": lines_lbl, "card": [round(v, 2) for v in card],
            "header_pt": round(hdr_size, 2), "label_pt": round(lbl_size, 2),
            "icon_thumb": thumb})

    ink.flush()

    # ---- save ----------------------------------------------------------------------
    tmp = SCRATCH / "Supplementary_Figure_S1.patched.pdf"
    doc.set_metadata({})
    doc.save(str(tmp), garbage=4, deflate=True)
    doc.close()

    check = fitz.open(str(tmp))
    txt = check[0].get_text().replace("\xa0", " ").replace("\xad", "-")
    missing = [f"Fig. {n}" for n in range(1, 8) if f"Fig. {n}" not in txt]
    if missing or "Receiver QC" not in txt or BAR_OLD_TOKEN in txt:
        raise SystemExit(f"[49c] self-check failed: missing={missing}, "
                         f"Receiver QC={'Receiver QC' in txt}, S29={'S29' in txt}")
    check.close()
    shutil.copy2(tmp, OUT_PDF)
    tmp.unlink(missing_ok=True)

    # ---- 300 DPI PNG ---------------------------------------------------------------
    if not Path(PDFTOPPM).exists():
        raise SystemExit(f"[49c] {PDFTOPPM} not found — cannot export the PNG")
    prefix = OUT_PNG.with_suffix("")
    rc = subprocess.run([PDFTOPPM, "-png", "-r", "300", "-singlefile",
                         str(OUT_PDF), str(prefix)], capture_output=True, text=True)
    if rc.returncode != 0:
        raise SystemExit(f"[49c] pdftoppm failed ({rc.returncode}): {rc.stderr.strip()}")
    produced = prefix.with_suffix(".png")
    if produced.exists() and produced != OUT_PNG:
        shutil.move(str(produced), str(OUT_PNG))
    elif prefix.exists() and prefix != OUT_PNG:      # some builds honour the literal name
        shutil.move(str(prefix), str(OUT_PNG))
    if not OUT_PNG.exists():
        raise SystemExit("[49c] PNG export produced no file at " + str(OUT_PNG))

    # ---- provenance + stale-combined warning --------------------------------------
    if ai_hash_before is not None:
        ai_hash_after = sha256(AI_SOURCE)
        if ai_hash_after != ai_hash_before:
            raise SystemExit("[49c] Figure_S1_Workflow.ai changed — aborting")
        audit["ai_sha256_unchanged"] = ai_hash_after

    combined = PROJ / "submission_HMG_20261206" / "Supplementary_Figures_S1_S4.pdf"
    if combined.exists() and combined.stat().st_mtime < OUT_PDF.stat().st_mtime:
        print("[49c] NOTE: Supplementary_Figures_S1_S4.pdf is older than the patched S1 PDF — "
              "re-run scripts/49b_build_hmg_supp_pdf.py before the package is considered final.")

    audit["checks"] = {"fig_1_to_7_in_text_layer": True, "receiver_qc_in_text_layer": True,
                       "s29_absent_from_text_layer": True,
                       "qc_head_redrawn": True, "thumbnails_embedded": len(thumbs)}
    audit["outputs"] = {"pdf": str(OUT_PDF), "pdf_sha256": sha256(OUT_PDF),
                        "pdf_bytes": OUT_PDF.stat().st_size,
                        "png": str(OUT_PNG), "png_bytes": OUT_PNG.stat().st_size,
                        "png_dpi": 300, "baseline": str(BASELINE),
                        "thumbnails_dir": str(THUMB_DIR)}
    AUDIT.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n")
    shutil.rmtree(SCRATCH, ignore_errors=True)

    print(f"[49c] bottom bar : union-redacted 2 lines -> "
          f"{new_head_text!r} / {new_qc_text!r} at original baselines "
          f"({head_size}pt / {size}pt Arial Bold)")
    print(f"[49c] card row   : {OLD_CARD_COUNT} stale cards -> 7 Genetics-First cards "
          f"(card {cw:.1f}x{ch:.1f} pt, gap {gap:.1f} pt)")
    print(f"[49c] thumbnails : 7 transparent panel PNGs (300 DPI) from Figure_1..7.pdf "
          f"-> {THUMB_DIR}")
    print(f"[49c] wrote      : {OUT_PDF} ({OUT_PDF.stat().st_size / 1024:.1f} KB) + "
          f"{OUT_PNG} (300 DPI)")
    print(f"[49c] audit      : {AUDIT}")


if __name__ == "__main__":
    sys.exit(main())
