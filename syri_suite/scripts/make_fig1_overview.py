# -*- coding: utf-8 -*-
"""
Figure 1 -- PanVariome overview.  Emits a hand-built SVG (no plotting library:
matplotlib's font rasteriser is broken in this environment), plus a matching
HTML wrapper so Chrome can print it to PDF / screenshot it to PNG at 600 dpi.

    C:/Users/Shenshulin/miniconda3/python.exe scripts/make_fig1_overview.py

All coordinates are millimetres, origin at the TOP-LEFT (natural for SVG).
Canvas 183 x 179 mm = full page width of most journals.
Every stage box carries a line-art pictogram so the figure reads without the
caption; icons use the same 0.42 mm stroke as the boxes.  Text is wrapped by
hand -- edit a label, re-run, look at the PNG.
"""

import io
import os

W, H = 183.0, 182.0
PT = 0.3528                     # 1 pt in mm

INK = "#1B1B1B"
MUTED = "#6B7280"
RULE = "#D7DCE3"
GRID = "#AEB6C2"
ARROW = "#8A94A6"

C = {
    "in":   ("#E9F2FA", "#2F6BA8"),
    "pre":  ("#FDF3E3", "#B9761E"),
    "ana":  ("#EAF4EC", "#2F7D4F"),
    "view": ("#F1ECF8", "#5F4B8B"),
}

out = []


def add(s):
    out.append(s)


def esc(s):
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


# --------------------------------------------------------------------------- #
# primitives
# --------------------------------------------------------------------------- #
def _op(o):
    return f' opacity="{o}"' if o is not None else ""


def rect(x, y, w, h, fill, stroke=None, rx=1.8, sw=0.30, dash=None, op=None):
    st = f'stroke="{stroke}" stroke-width="{sw}"' if stroke else 'stroke="none"'
    da = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
        f'rx="{rx}" fill="{fill}" {st}{da}{_op(op)}/>')


def srect(x, y, w, h, stroke, fill="none", rx=0.3, sw=0.42, op=None):
    add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
        f'rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"'
        f'{_op(op)}/>')


def sline(x1, y1, x2, y2, stroke, sw=0.42, op=None, dash=None):
    da = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
        f'stroke="{stroke}" stroke-width="{sw}" stroke-linecap="round"'
        f'{da}{_op(op)}/>')


def spath(d, stroke, fill="none", sw=0.42, op=None):
    add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" '
        f'stroke-linejoin="round" stroke-linecap="round"{_op(op)}/>')


def scircle(cx, cy, r, stroke, fill="none", sw=0.42, op=None):
    add(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="{sw}"{_op(op)}/>')


def sellipse(cx, cy, rx, ry, stroke, fill="none", sw=0.42, op=None):
    add(f'<ellipse cx="{cx:.2f}" cy="{cy:.2f}" rx="{rx:.2f}" ry="{ry:.2f}" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{_op(op)}/>')


def text(x, y, s, pt, weight="normal", fill=INK, anchor="middle",
         style="normal"):
    add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{pt * PT:.3f}" '
        f'font-weight="{weight}" font-style="{style}" fill="{fill}" '
        f'text-anchor="{anchor}" dominant-baseline="central">{esc(s)}</text>')


# --------------------------------------------------------------------------- #
# pictograms -- each draws inside a ~13 x 8 mm box centred on (cx, cy)
# --------------------------------------------------------------------------- #
def ic_align(cx, cy, ec):
    """Two genomes aligning; the lower one has a deletion."""
    w, bh = 13.0, 1.35
    srect(cx - w / 2, cy - 3.4, w, bh, ec, rx=bh / 2)
    srect(cx - w / 2, cy + 2.05, w * 0.58, bh, ec, rx=bh / 2)
    srect(cx - w / 2 + w * 0.70, cy + 2.05, w * 0.30, bh, ec, rx=bh / 2)
    for x0, x1 in ((-4.6, -3.1), (-0.2, 0.4), (3.3, 4.5)):
        sline(cx + x0, cy - 2.05, cx + x1, cy + 2.05, ec, 0.28, op=0.5,
              dash="0.7 0.55")


def ic_filter_index(cx, cy, ec):
    """Funnel (filtering) feeding a database cylinder (index)."""
    fx = cx - 3.5
    spath(f"M {fx - 2.9:.2f},{cy - 3.0:.2f} L {fx + 2.9:.2f},{cy - 3.0:.2f} "
          f"L {fx + 0.95:.2f},{cy + 0.2:.2f} L {fx + 0.95:.2f},{cy + 3.0:.2f} "
          f"L {fx - 0.95:.2f},{cy + 3.0:.2f} L {fx - 0.95:.2f},{cy + 0.2:.2f} Z",
          ec)
    dx = cx + 3.9
    sellipse(dx, cy - 2.5, 2.3, 0.82, ec, fill="#FFFFFF")
    sline(dx - 2.3, cy - 2.5, dx - 2.3, cy + 2.5, ec)
    sline(dx + 2.3, cy - 2.5, dx + 2.3, cy + 2.5, ec)
    spath(f"M {dx - 2.3:.2f},{cy + 2.5:.2f} A 2.3 0.82 0 0 0 "
          f"{dx + 2.3:.2f},{cy + 2.5:.2f}", ec)
    spath(f"M {dx - 2.3:.2f},{cy - 0.1:.2f} A 2.3 0.82 0 0 0 "
          f"{dx + 2.3:.2f},{cy - 0.1:.2f}", ec, op=0.55)


def ic_chrom_sv(cx, cy, ec):
    """A banded chromosome (karyotype style) with SV event marks below it."""
    w, h = 13.0, 3.2
    x0, y0 = cx - w / 2, cy - 2.2
    srect(x0, y0, w, h, ec, rx=0.7, sw=0.45)
    # cytobands
    bands = [(0.25, 2.0, 0.20), (2.45, 1.4, 0.45), (4.05, 2.5, 0.14),
             (6.75, 1.2, 0.52), (8.15, 2.3, 0.26), (10.65, 1.2, 0.40)]
    for bx, bw, op in bands:
        srect(x0 + bx, y0 + 0.35, bw, h - 0.7, ec, fill=ec, rx=0.15, sw=0,
              op=op)
    # events: deletion (double tick) and insertion (arrowhead), below the bar
    sline(cx - 2.2, y0 + h, cx - 2.2, cy + 2.9, ec, 0.62)
    sline(cx - 1.2, y0 + h, cx - 1.2, cy + 2.9, ec, 0.62)
    sline(cx + 2.6, y0 + h, cx + 2.6, cy + 2.0, ec, 0.34, op=0.85)
    spath(f"M {cx + 1.9:.2f},{cy + 2.0:.2f} l 0.7,0.85 l 0.7,-0.85 Z", ec,
          fill=ec, sw=0.2, op=0.85)


def ic_dashboard(cx, cy, ec, grid=False):
    """An application window; either a bar+donut report or a heatmap."""
    srect(cx - 6.3, cy - 3.6, 12.6, 7.2, ec, rx=1.0)
    sline(cx - 6.3, cy - 1.9, cx + 6.3, cy - 1.9, ec, 0.30, op=0.55)
    for i in range(2):
        scircle(cx - 5.5 + i * 1.05, cy - 2.75, 0.28, ec, op=0.55)
    if grid:
        for j in range(3):
            for i in range(6):
                o = 0.14 + 0.22 * ((i * 2 + j) % 3)
                srect(cx - 5.6 + i * 1.55, cy - 0.75 + j * 1.35, 1.35, 1.15,
                      ec, fill=ec, rx=0.15, sw=0, op=o)
        scircle(cx + 3.4, cy + 0.6, 1.5, ec)
        spath(f"M {cx + 3.4:.2f},{cy + 0.6:.2f} l 0,-2.0", ec, sw=0.3)
        spath(f"M {cx + 3.4:.2f},{cy + 0.6:.2f} l 1.5,0.6", ec, sw=0.3)
    else:
        for bx, bh in ((-4.9, 1.5), (-3.4, 2.8), (-1.9, 2.1)):
            srect(cx + bx, cy + 2.9 - bh, 1.15, bh, ec, rx=0.15)
        scircle(cx + 3.2, cy + 0.7, 1.6, ec)
        spath(f"M {cx + 3.2:.2f},{cy + 0.7:.2f} l 0,-2.1", ec, sw=0.3)
        spath(f"M {cx + 3.2:.2f},{cy + 0.7:.2f} l 1.6,0.7", ec, sw=0.3)


def ic_table(cx, cy, ec):
    """A count matrix (GeneCount / trait table)."""
    srect(cx - 5.9, cy - 3.4, 11.8, 6.8, ec, rx=0.6)
    srect(cx - 5.9, cy - 3.4, 11.8, 1.8, ec, fill=ec, rx=0.6, sw=0, op=0.14)
    for yy in (cy - 0.4, cy + 1.4):
        sline(cx - 5.9, yy, cx + 5.9, yy, ec, 0.26, op=0.55)
    for xx in (cx - 2.4, cx + 1.2):
        sline(xx, cy - 3.4, xx, cy + 3.4, ec, 0.26, op=0.55)


def ic_network(cx, cy, ec):
    """Reciprocal-best-hit graph collapsing into orthologous groups."""
    nodes = [(-4.6, -1.7), (-1.9, -2.9), (-0.7, 0.9), (2.0, -1.2),
             (4.5, 1.6), (0.8, 3.0)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5), (1, 3), (0, 2)]
    for a, b in edges:
        sline(cx + nodes[a][0], cy + nodes[a][1],
              cx + nodes[b][0], cy + nodes[b][1], ec, 0.28, op=0.55)
    for nx, ny in nodes:
        scircle(cx + nx, cy + ny, 0.82, ec, fill="#FFFFFF", sw=0.40)


def ic_heatmap(cx, cy, ec):
    """Genome x OG copy-number matrix."""
    cols, rows, cw, ch, gap = 6, 3, 1.75, 1.85, 0.18
    x0 = cx - (cols * cw + (cols - 1) * gap) / 2
    y0 = cy - (rows * ch + (rows - 1) * gap) / 2
    vals = [[0.14, 0.34, 0.68, 0.88, 0.40, 0.20],
            [0.20, 0.54, 0.84, 0.58, 0.30, 0.14],
            [0.12, 0.24, 0.48, 0.72, 0.44, 0.26]]
    for j in range(rows):
        for i in range(cols):
            srect(x0 + i * (cw + gap), y0 + j * (ch + gap), cw, ch, ec,
                  fill=ec, rx=0.15, sw=0, op=vals[j][i])


def ic_curve(cx, cy, ec):
    """Core-pan accumulation curve."""
    spath(f"M {cx - 5.4:.2f},{cy - 3.0:.2f} L {cx - 5.4:.2f},{cy + 3.1:.2f} "
          f"L {cx + 5.6:.2f},{cy + 3.1:.2f}", ec, sw=0.38)
    spath(f"M {cx - 5.1:.2f},{cy + 2.7:.2f} C {cx - 2.4:.2f},{cy + 2.5:.2f} "
          f"{cx - 1.3:.2f},{cy + 0.6:.2f} {cx + 0.2:.2f},{cy - 0.5:.2f} "
          f"C {cx + 2.2:.2f},{cy - 2.1:.2f} {cx + 3.8:.2f},{cy - 2.7:.2f} "
          f"{cx + 5.1:.2f},{cy - 2.8:.2f}", ec, sw=0.46)
    for px, py in ((cx - 2.6, cy + 2.1), (cx + 0.9, cy - 0.9), (cx + 4.4, cy - 2.6)):
        scircle(px, py, 0.40, ec, fill="#FFFFFF", sw=0.38)


def ic_chrom_small(cx, cy, ec):
    srect(cx - 3.0, cy - 0.6, 6.0, 1.2, ec, rx=0.6)
    for dx in (-1.1, 0.7):
        sline(cx + dx, cy - 0.6, cx + dx, cy + 0.6, ec, 0.55)


def ic_venn_small(cx, cy, ec):
    for dx, dy in ((-0.9, -0.3), (0.9, -0.3), (0.0, 0.7)):
        scircle(cx + dx, cy + dy, 1.45, ec, op=0.85, sw=0.40)



# --------------------------------------------------------------------------- #
# mini pictograms for the view list (~3.4 mm, one per analysis view)
# --------------------------------------------------------------------------- #
def m_doc(cx, cy, ec):
    srect(cx - 1.25, cy - 1.55, 2.5, 3.1, ec, rx=0.32, sw=0.30)
    for dy in (-0.65, 0.0, 0.65):
        sline(cx - 0.75, cy + dy, cx + 0.75, cy + dy, ec, 0.20, op=0.65)


def m_dash(cx, cy, ec):
    srect(cx - 1.7, cy - 1.3, 3.4, 2.6, ec, rx=0.3, sw=0.30)
    sline(cx - 1.7, cy - 0.5, cx + 1.7, cy - 0.5, ec, 0.18, op=0.5)
    for bx, bh in ((-1.35, 0.45), (-0.7, 0.9)):
        srect(cx + bx, cy + 1.05 - bh, 0.42, bh, ec, fill=ec, rx=0.08, sw=0,
              op=0.55)
    scircle(cx + 0.95, cy + 0.5, 0.62, ec, sw=0.28)
    sline(cx + 0.95, cy + 0.5, cx + 0.95, cy - 0.1, ec, 0.22)


def m_donut(cx, cy, ec):
    spath(f"M {cx:.2f},{cy:.2f} L {cx:.2f},{cy - 1.3:.2f} "
          f"A 1.3 1.3 0 0 1 {cx + 1.13:.2f},{cy - 0.65:.2f} Z",
          ec, fill=ec, sw=0.15, op=0.32)
    scircle(cx, cy, 1.3, ec, sw=0.42)
    scircle(cx, cy, 0.5, ec, fill="#FFFFFF", sw=0.30)


def m_bars(cx, cy, ec):
    for i, h in enumerate((0.85, 1.55, 1.15, 2.15)):
        srect(cx - 1.45 + i * 0.78, cy + 1.2 - h, 0.52, h, ec, fill=ec,
              rx=0.08, sw=0, op=0.72)


def m_search(cx, cy, ec):
    scircle(cx - 0.35, cy - 0.35, 1.0, ec, sw=0.38)
    sline(cx + 0.45, cy + 0.45, cx + 1.45, cy + 1.45, ec, 0.42)


def m_table(cx, cy, ec):
    srect(cx - 1.55, cy - 1.25, 3.1, 2.5, ec, rx=0.24, sw=0.30)
    sline(cx - 1.55, cy - 0.4, cx + 1.55, cy - 0.4, ec, 0.18, op=0.5)
    sline(cx - 0.35, cy - 1.25, cx - 0.35, cy + 1.25, ec, 0.18, op=0.5)


def m_exons(cx, cy, ec):
    sline(cx - 1.6, cy, cx + 1.6, cy, ec, 0.22, op=0.65)
    for bx, bw in ((-1.45, 0.5), (-0.35, 0.65), (0.8, 0.5)):
        srect(cx + bx, cy - 0.75, bw, 1.5, ec, fill=ec, rx=0.1, sw=0, op=0.55)


def m_network(cx, cy, ec):
    pts = ((-1.1, -0.9), (1.2, -1.0), (0.0, 1.1))
    for a, b in ((0, 1), (0, 2), (1, 2)):
        sline(cx + pts[a][0], cy + pts[a][1], cx + pts[b][0], cy + pts[b][1],
              ec, 0.20, op=0.5)
    for px, py in pts:
        scircle(cx + px, cy + py, 0.42, ec, fill="#FFFFFF", sw=0.30)


def m_upload(cx, cy, ec):
    sline(cx, cy + 0.75, cx, cy - 0.45, ec, 0.34)
    spath(f"M {cx - 0.62:.2f},{cy - 0.35:.2f} L {cx:.2f},{cy - 1.15:.2f} "
          f"L {cx + 0.62:.2f},{cy - 0.35:.2f} Z", ec, fill=ec, sw=0.15)
    spath(f"M {cx - 1.35:.2f},{cy + 0.45:.2f} L {cx - 1.35:.2f},{cy + 1.25:.2f} "
          f"L {cx + 1.35:.2f},{cy + 1.25:.2f} L {cx + 1.35:.2f},{cy + 0.45:.2f}",
          ec, sw=0.34)


def m_curve(cx, cy, ec):
    sline(cx - 1.5, cy - 1.4, cx - 1.5, cy + 1.5, ec, 0.32, op=0.7)
    sline(cx - 1.5, cy + 1.5, cx + 1.5, cy + 1.5, ec, 0.32, op=0.7)
    spath(f"M {cx - 1.4:.2f},{cy + 1.25:.2f} C {cx - 0.5:.2f},{cy + 1.15:.2f} "
          f"{cx - 0.3:.2f},{cy + 0.1:.2f} {cx + 0.4:.2f},{cy - 0.55:.2f} "
          f"C {cx + 1.0:.2f},{cy - 1.05:.2f} {cx + 1.2:.2f},{cy - 1.15:.2f} "
          f"{cx + 1.4:.2f},{cy - 1.2:.2f}", ec, sw=0.42)


def m_heatmap(cx, cy, ec):
    vals = ((0.15, 0.45, 0.80), (0.30, 0.70, 0.35), (0.10, 0.25, 0.55))
    for j in range(3):
        for i in range(3):
            srect(cx - 1.45 + i * 1.02, cy - 1.4 + j * 1.02, 0.86, 0.86, ec,
                  fill=ec, rx=0.1, sw=0, op=vals[j][i])


def m_scatter(cx, cy, ec):
    sline(cx - 1.5, cy - 1.4, cx - 1.5, cy + 1.5, ec, 0.26, op=0.7)
    sline(cx - 1.5, cy + 1.5, cx + 1.5, cy + 1.5, ec, 0.26, op=0.7)
    for px, py in ((-0.9, 1.0), (-0.5, 0.3), (0.1, 0.65), (0.5, -0.3),
                   (1.0, -0.8)):
        scircle(cx + px, cy + py, 0.30, ec, fill=ec, sw=0.1)


def m_box(cx, cy, ec):
    sline(cx, cy - 1.45, cx, cy - 0.55, ec, 0.26, op=0.75)
    sline(cx, cy + 0.55, cx, cy + 1.45, ec, 0.26, op=0.75)
    sline(cx - 0.6, cy - 1.45, cx + 0.6, cy - 1.45, ec, 0.26, op=0.75)
    sline(cx - 0.6, cy + 1.45, cx + 0.6, cy + 1.45, ec, 0.26, op=0.75)
    srect(cx - 1.35, cy - 0.55, 2.7, 1.1, ec, fill=ec, rx=0.15, sw=0.30,
          op=0.22)
    sline(cx, cy - 0.55, cx, cy + 0.55, ec, 0.26)


# --------------------------------------------------------------------------- #
# blocks
# --------------------------------------------------------------------------- #
def panel_head(y, letter, title):
    text(4.0, y, letter, 9.2, "bold", INK, "start")
    text(9.5, y, title, 7.6, "normal", INK, "start")


def stage_box(x, y, w, h, title, lines, kind, icon=None, note=None):
    fc, ec = C[kind]
    rect(x, y, w, h, fc, ec, rx=1.8, sw=0.30)
    if icon:
        icon(x + w / 2, y + 7.4, ec)
    text(x + w / 2, y + 14.1, title, 7.0, "bold", INK)
    ly = y + 17.7
    for ln in lines:
        text(x + w / 2, ly, ln, 6.2, "normal", INK)
        ly += 2.55
    if note:
        text(x + w / 2, ly + 0.15, note, 5.7, "normal", MUTED, style="italic")


def arrow(x0, y0, x1, y1, lw=0.26):
    hl, hw = 1.55, 0.62
    add(f'<line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1 - hl:.2f}" y2="{y1:.2f}" '
        f'stroke="{ARROW}" stroke-width="{lw}" stroke-linecap="round"/>')
    add(f'<polygon points="{x1:.2f},{y1:.2f} {x1 - hl:.2f},{y1 - hw:.2f} '
        f'{x1 - hl:.2f},{y1 + hw:.2f}" fill="{ARROW}"/>')


def track_label(y, glyph, s, colour, glyph_fn):
    glyph_fn(7.0, y, colour)
    text(12.0, y, s, 6.5, "bold", colour, "start")


# =========================================================================== #
# panel a -- workflow
# =========================================================================== #
panel_head(7.0, "a", "Analysis workflow of the two analysis modules")

BW = [40.0, 36.0, 44.0, 40.0]
BX = [4.0]
for w in BW[:-1]:
    BX.append(BX[-1] + w + 5.0)          # 4, 49, 90, 139

T1, T2, BH = 21.5, 59.0, 27.0

track_label(16.8, None, "STRUCTURAL VARIATION MODULE", C["in"][1], ic_chrom_small)
stage_box(BX[0], T1, BW[0], BH, "SYRI outputs", [
    ".out whole-genome alignments",
    "GFF3 gene annotation",
], "in", ic_align)

stage_box(BX[1], T1, BW[1], BH, "Preprocessing", [
    "5 SV classes, length \u2265 10 bp",
    "build SQLite index",
], "pre", ic_filter_index)

stage_box(BX[2], T1, BW[2], BH, "SV analytics", [
    "type counts \u00b7 length density",
    "shared SVs \u00b7 gene-window counts",
], "ana", ic_chrom_sv)

stage_box(BX[3], T1, BW[3], BH, "7 interactive views", [
    "dashboard \u00b7 statistics \u00b7 plots",
    "gene query \u00b7 SV details",
    "gene annotation",
], "view", ic_dashboard, note="PNG / PDF / SVG / CSV")

track_label(54.3, None, "PANGENOME MODULE", C["ana"][1], ic_venn_small)
stage_box(BX[0], T2, BW[0], BH, "Orthology input", [
    "GeneCount + trait table",
    "protein FASTA of a gene family",
], "in", ic_table)

stage_box(BX[1], T2, BW[1], BH, "Preprocessing", [
    "orthologr + DIAMOND2 (RBH)",
    "derive OG matrix",
], "pre", ic_network)

stage_box(BX[2], T2, BW[2], BH, "Pangenome analytics", [
    "occupancy \u00b7 copy number",
    "core\u2013pan curve \u00b7 OG\u2013trait test",
], "ana", ic_heatmap)

stage_box(BX[3], T2, BW[3], BH, "8 interactive views", [
    "composition \u00b7 core\u2013pan",
    "heatmap \u00b7 association",
], "view", lambda cx, cy, ec: ic_dashboard(cx, cy, ec, grid=True),
    note="PNG / PDF / SVG / CSV")

for i in range(3):
    arrow(BX[i] + BW[i] + 0.55, T1 + BH / 2, BX[i + 1] - 0.55, T1 + BH / 2)
    arrow(BX[i] + BW[i] + 0.55, T2 + BH / 2, BX[i + 1] - 0.55, T2 + BH / 2)

# =========================================================================== #
# panel b -- module inventory
# =========================================================================== #
panel_head(92.5, "b", "Interactive views grouped by module")

CARD_TOP, CARD_H, HEAD_H = 96.5, 41.0, 7.4


def card(x, w, title, subtitle, items, kind):
    fc, ec = C[kind]
    rect(x, CARD_TOP, w, CARD_H, "#FFFFFF", ec, rx=2.0, sw=0.34)
    rect(x, CARD_TOP, w, HEAD_H, fc, None, rx=2.0, sw=0)
    rect(x, CARD_TOP + HEAD_H - 2.0, w, 2.0, fc, None, rx=0, sw=0)
    text(x + 3.2, CARD_TOP + HEAD_H / 2 + 0.2, title, 7.2, "bold", INK, "start")
    text(x + w - 3.2, CARD_TOP + HEAD_H / 2 + 0.2, subtitle, 6.1, "normal",
         MUTED, "end")
    row_h = (CARD_H - HEAD_H - 2.2) / len(items)
    y = CARD_TOP + HEAD_H + 1.1
    for num, txt, glyph in items:
        cy = y + row_h / 2
        if glyph:
            glyph(x + 4.8, cy, ec)
        if num:
            text(x + 9.3, cy, num, 6.3, "bold", ec, "start")
            text(x + 12.9, cy, txt, 6.3, "normal", INK, "start")
        else:
            text(x + 12.9, cy, txt, 5.9, "normal", MUTED, "start", "italic")
        y += row_h


card(4.0, 86.0, "Structural variation module", "7 views", [
    ("1", "File scan and SV statistics", m_doc),
    ("2", "Data dashboard: KPI, chromosome map, SV sharing", m_dash),
    ("3", "Type statistics: composition, length density", m_donut),
    ("4", "Visualization: stacked bars, density curves", m_bars),
    ("5", "Gene query: window counts, INS/DEL track, SV matrix", m_search),
    ("6", "Structural variant details", m_table),
    ("7", "Gene annotation: promoter, UTR, CDS", m_exons),
    ("", "\u2020 gene-model projection across genomes", m_exons),
], "in")

card(93.0, 86.0, "Pangenome module", "8 views", [
    ("1", "Homology inference: orthologr + DIAMOND2", m_network),
    ("2", "Data import and genome-name check", m_upload),
    ("3", "Pangenome composition: five occupancy classes", m_donut),
    ("4", "Core\u2013Pan accumulation curve with 95% CI", m_curve),
    ("5", "Copy-number heatmap", m_heatmap),
    ("6", "Multi-state OG association (Spearman)", m_scatter),
    ("7", "Two-state OG association (Welch t, BH-FDR)", m_box),
    ("8", "Single-OG lookup", m_search),
], "ana")

# =========================================================================== #
# panel c -- the two editions
# =========================================================================== #
panel_head(142.5, "c", "Two editions of the same code base")

COLS = [(4.0, 62.0), (66.0, 56.0), (122.0, 57.0)]
HEAD_TOP, HEAD_H2, ROW_H = 147.5, 4.6, 3.80
HEADERS = ["Feature", "Online edition (bpmdb.info/PanVariome)",
           "Standalone edition (local package)"]
ROWS = [
    ("Access", "web browser, no installation",
     "local browser, works offline"),
    ("Data provided", "15 B. napus genomes, pre-built index",
     "same dataset, bundled"),
    ("User SV data", "4 of 7 views, no upload",
     "all 7 views, .out + GFF3 upload"),
    ("Gene-model comparison", "not supported", "supported"),
    ("Homology inference", "remote OrthoFinder server",
     "orthologr + DIAMOND2, on-device"),
    ("Data locality", "computation on the server",
     "all computation stays local"),
]

rect(4.0, HEAD_TOP, 175.0, HEAD_H2, "#ECEEF3", None, rx=0.6, sw=0)
for (x, w), hdr in zip(COLS, HEADERS):
    text(x + 2.0, HEAD_TOP + HEAD_H2 / 2, hdr, 6.45, "bold", INK, "start")

y = HEAD_TOP + HEAD_H2
for i, row in enumerate(ROWS):
    if i % 2 == 1:
        rect(4.0, y, 175.0, ROW_H, "#FAFBFC", None, rx=0, sw=0)
    for (x, w), cell in zip(COLS, row):
        muted = (x > 4.0 and cell.startswith("not supported"))
        text(x + 2.0, y + ROW_H / 2, cell, 6.3, "normal",
             MUTED if muted else INK, "start",
             "italic" if muted else "normal")
    y += ROW_H
    add(f'<line x1="4" y1="{y:.2f}" x2="179" y2="{y:.2f}" stroke="{RULE}" '
        f'stroke-width="0.18"/>')

add(f'<line x1="4" y1="{HEAD_TOP}" x2="179" y2="{HEAD_TOP}" '
    f'stroke="{GRID}" stroke-width="0.26"/>')
add(f'<line x1="4" y1="{HEAD_TOP + HEAD_H2}" x2="179" '
    f'y2="{HEAD_TOP + HEAD_H2}" stroke="{GRID}" stroke-width="0.26"/>')

# =========================================================================== #
# footnote
# =========================================================================== #
add(f'<text x="4" y="{H - 2.4:.2f}" font-size="{5.7 * PT:.3f}" '
    f'font-style="italic" fill="{MUTED}" text-anchor="start" '
    f'dominant-baseline="central">RBH, reciprocal best hit;  OG, orthologous '
    f'group;  SV, structural variant;  CI, confidence interval.   '
    f'\u2020 Standalone edition only.</text>')

# =========================================================================== #
# write
# =========================================================================== #
svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
       f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}mm" height="{H}mm" '
       f'viewBox="0 0 {W} {H}" version="1.1">\n'
       f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>\n'
       + "\n".join(out) + "\n</svg>\n")

here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
figdir = os.path.join(here, "docs", "figures")
os.makedirs(figdir, exist_ok=True)

svg_path = os.path.join(figdir, "Fig1_syri_suite_overview.svg")
with io.open(svg_path, "w", encoding="utf-8", newline="\n") as f:
    f.write(svg)

html = f"""<!doctype html>
<html><head><meta charset="utf-8">
<style>
  @page {{ size: {W}mm {H}mm; margin: 0; }}
  html, body {{ margin: 0; padding: 0; background: #fff; }}
  img {{ display: block; width: {W}mm; height: {H}mm; }}
</style></head>
<body><img src="Fig1_syri_suite_overview.svg"></body></html>
"""
html_path = os.path.join(figdir, "_fig1_print.html")
with io.open(html_path, "w", encoding="utf-8", newline="\n") as f:
    f.write(html)

print("svg :", svg_path, os.path.getsize(svg_path) // 1024, "KB")
print("html:", html_path)
print("png : window %d x %d px" % (round(W * 96 / 25.4), round(H * 96 / 25.4)))
