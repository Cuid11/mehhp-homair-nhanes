# -*- coding: utf-8 -*-
"""cover_letter_EI.md -> Cover_Letter.docx（Times New Roman 12，1.15 倍行距）"""
import re
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_LINE_SPACING
from docx.oxml.ns import qn

SRC = r"D:\投稿\网络毒理学\网络毒理学\投稿包_源文件存档\cover_letter_EI.md"
OUT = r"D:\投稿\网络毒理学\网络毒理学\投稿包\Cover_Letter.docx"

doc = Document()
normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(12)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
sec = doc.sections[0]
sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Cm(2.54)

def add_runs(p, text):
    for tok in re.split(r"(\*\*.+?\*\*)", text):
        if not tok:
            continue
        bold, t = tok.startswith("**") and tok.endswith("**"), tok
        if bold:
            t = tok[2:-2]
        r = p.add_run(t)
        r.bold = bold
        r.font.size = Pt(12)

for line in open(SRC, encoding="utf-8").read().splitlines():
    s = line.rstrip()
    if not s or s.strip() == "---":
        continue
    p = doc.add_paragraph()
    f = p.paragraph_format
    f.line_spacing = 1.15
    f.space_after = Pt(6)
    if s.startswith("## "):
        r = p.add_run(s[3:].strip()); r.bold = True; r.font.size = Pt(13)
        f.space_before = Pt(10)
    elif s.startswith("# "):
        r = p.add_run(s[2:].strip()); r.bold = True; r.font.size = Pt(14)
        f.space_after = Pt(10)
    elif s.startswith("- [ ]"):
        add_runs(p, "☐ " + s[5:].strip())
        f.left_indent = Cm(0.5)
    elif s.startswith("- "):
        add_runs(p, "– " + s[2:].strip())
        f.left_indent = Cm(0.5)
    else:
        add_runs(p, s)

doc.save(OUT)
print("saved", OUT)
