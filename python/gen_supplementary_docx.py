# -*- coding: utf-8 -*-
"""Supplementary_Materials.md -> Word 版（复用 manuscript 排版规范）"""
import re
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SRC = r"D:\投稿\网络毒理学\网络毒理学\投稿包_源文件存档\Supplementary_Materials.md"
OUT = r"D:\投稿\网络毒理学\网络毒理学\投稿包\Supplementary_Materials.docx"

doc = Document()
normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(11)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
sec = doc.sections[0]
sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Cm(2.54)
hdr = sec.header.paragraphs[0]
hdr.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = hdr.add_run("Supplementary Materials — MEHHP and early insulin resistance (NHANES 2011–2018)")
r.font.size = Pt(9); r.font.name = "Times New Roman"
ftr = sec.footer.paragraphs[0]
ftr.alignment = WD_ALIGN_PARAGRAPH.CENTER
fld = OxmlElement("w:fldSimple"); fld.set(qn("w:instr"), " PAGE ")
ftr._p.append(fld)

def add_runs(p, text, base_bold=False, base_italic=False, size=None):
    for tok in re.split(r"(\*\*.+?\*\*|\*[^*]+?\*)", text):
        if not tok:
            continue
        bold, italic, t = base_bold, base_italic, tok
        if tok.startswith("**") and tok.endswith("**"):
            bold, t = True, tok[2:-2]
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            italic, t = True, tok[1:-1]
        r = p.add_run(t)
        r.bold = bold; r.italic = italic
        if size: r.font.size = size

def para(text, size=11, bold=False, italic=False, space_before=0, space_after=4, keep_next=False):
    # keep_next 一律不启用：Word 中 keep-with-next 会在段前显示小方块标记
    p = doc.add_paragraph()
    f = p.paragraph_format
    f.space_before = Pt(space_before); f.space_after = Pt(space_after)
    f.line_spacing = 1.3
    add_runs(p, text, base_bold=bold, base_italic=italic, size=Pt(size))
    return p

DARK = RGBColor(0x1A, 0x1A, 0x1A)

def set_cell_borders(tbl):
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement(f"w:{edge}")
        e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "4"); e.set(qn("w:color"), "999999")
        borders.append(e)
    tbl._tbl.tblPr.append(borders)

def shade(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    sh = OxmlElement("w:shd"); sh.set(qn("w:val"), "clear"); sh.set(qn("w:fill"), fill)
    tcPr.append(sh)

def repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    th = OxmlElement("w:tblHeader"); th.set(qn("w:val"), "true")
    trPr.append(th)

def emit_table(rows):
    rows = [r for r in rows if not all(set(c) <= set("-: ") for c in r)]
    ncol = max(len(r) for r in rows)
    tbl = doc.add_table(rows=len(rows), cols=ncol)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_cell_borders(tbl)
    for i, row in enumerate(rows):
        for j in range(ncol):
            cell = tbl.cell(i, j)
            cp = cell.paragraphs[0]
            cp.paragraph_format.line_spacing = 1.0
            cp.paragraph_format.space_after = Pt(1)
            txt = (row[j] if j < len(row) else "").replace("&nbsp;&nbsp;", "    ")
            add_runs(cp, txt, size=Pt(8))
            for rr in cp.runs:
                rr.font.name = "Times New Roman"
                rr._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
            if i == 0:
                shade(cell, "EEF3F6")
                for rr in cp.runs: rr.bold = True
    repeat_header(tbl.rows[0])
    para("", size=6, space_after=2)

FIG_MAP = {
    "FigS1_subgroup_forest.png": r"D:\投稿\网络毒理学\网络毒理学\nhanes_matrix_out\figs\FigS1_subgroup_forest.png",
    "FigS2_ML_early_IR.png": r"D:\投稿\网络毒理学\网络毒理学\投稿包_源文件存档\figures_old\FigS2_ML_early_IR.png",
    "FigS3_SHAP_MEHHP_obesity.png": r"D:\投稿\网络毒理学\网络毒理学\投稿包_源文件存档\figures_old\FigS3_SHAP_MEHHP_obesity.png",
    "FigS4_directional_cancellation_simulation.png": r"D:\投稿\网络毒理学\网络毒理学\投稿包_源文件存档\figures_old\FigS4_directional_cancellation_simulation.png",
}
FIG_RE = re.compile(r"\s*File:\s*`figures/(FigS[^`]+\.png)`\.?\s*")

def add_figure(png_name):
    path = FIG_MAP[png_name]
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(4); p.paragraph_format.space_after = Pt(6)
    p.add_run().add_picture(path, width=Cm(15.5))

lines = open(SRC, encoding="utf-8").read().splitlines()
i = 0
n_fig = 0
while i < len(lines):
    ln = lines[i]
    s = ln.strip()
    if s.startswith("|"):
        block = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            block.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
            i += 1
        emit_table(block)
        continue
    if s.startswith("# "):
        para(s[2:], size=15, bold=True, space_before=6, space_after=8, keep_next=True)
    elif s.startswith("## "):
        para(s[3:], size=13, bold=True, space_before=12, space_after=4, keep_next=True)
    elif s.startswith("### "):
        para(s[4:], size=11.5, bold=True, space_before=8, space_after=3, keep_next=True)
    elif s in ("---", ""):
        pass
    else:
        m = FIG_RE.search(s)
        if m:
            s = FIG_RE.sub("", s).rstrip()
            para(s, keep_next=True)
            add_figure(m.group(1))
            n_fig += 1
        else:
            para(s)
    i += 1

doc.save(OUT)
print("saved", OUT, "| figures embedded:", n_fig)
