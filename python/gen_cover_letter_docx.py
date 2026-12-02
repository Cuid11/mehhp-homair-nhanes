# -*- coding: utf-8 -*-
"""cover_letter_EI.md -> Cover_Letter.docx（纯英文信体 + Highlights）及 Highlights.docx（独立上传用）"""
import re
from docx import Document
from docx.shared import Pt, Cm
from docx.oxml.ns import qn

SRC = r"D:\投稿\网络毒理学\网络毒理学\投稿包_源文件存档\cover_letter_EI.md"
OUT_LETTER = r"D:\投稿\网络毒理学\网络毒理学\投稿包\Cover_Letter.docx"
OUT_HL = r"D:\投稿\网络毒理学\网络毒理学\投稿包\Highlights.docx"

lines = open(SRC, encoding="utf-8").read().splitlines()

# --- 切段：信体 / Highlights / checklist（checklist 不进 docx） ---
i_hl = next(i for i, l in enumerate(lines) if l.startswith("## Highlights"))
i_ck = next((i for i, l in enumerate(lines) if l.startswith("## 投稿材料 Checklist")), len(lines))
letter_lines = lines[1:i_hl]          # 跳过文件自身的 "## Cover Letter" 标题
hl_lines = lines[i_hl + 1:i_ck]

def clean(block):
    return [l.rstrip() for l in block if l.strip() and l.strip() != "---"]

letter_lines = clean(letter_lines)
hl_lines = clean(hl_lines)

def new_doc():
    doc = Document()
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(12)
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
    sec = doc.sections[0]
    sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Cm(2.54)
    return doc

def add_runs(p, text, size=12):
    for tok in re.split(r"(\*\*.+?\*\*)", text):
        if not tok:
            continue
        bold, t = tok.startswith("**") and tok.endswith("**"), tok
        if bold:
            t = tok[2:-2]
        r = p.add_run(t)
        r.bold = bold
        r.font.size = Pt(size)

def add_para(doc, s, bold=False, size=12, space_before=0):
    p = doc.add_paragraph()
    f = p.paragraph_format
    f.line_spacing = 1.15
    f.space_after = Pt(6)
    f.space_before = Pt(space_before)
    add_runs(p, s, size=size)
    if bold:
        for r in p.runs:
            r.bold = True
    return p

# --- Cover_Letter.docx：信体 + Highlights ---
doc = new_doc()
for s in letter_lines:
    add_para(doc, s)
add_para(doc, "Highlights", bold=True, size=13, space_before=12)
for s in hl_lines:
    add_para(doc, s)
doc.save(OUT_LETTER)
print("saved", OUT_LETTER)

# --- Highlights.docx：独立上传栏位用 ---
doc2 = new_doc()
add_para(doc2, "Highlights", bold=True, size=14, space_before=0)
for s in hl_lines:
    add_para(doc2, s)
doc2.save(OUT_HL)
print("saved", OUT_HL)

# --- 自检：两个 docx 均不得含中文 ---
cjk = re.compile(r"[一-鿿]")
for path in (OUT_LETTER, OUT_HL):
    from docx import Document as D
    bad = [p.text for p in D(path).paragraphs if cjk.search(p.text)]
    print(path.split("\\")[-1], "| paragraphs:", len(D(path).paragraphs), "| CJK:", len(bad))
    for b in bad:
        print("   !!", b[:80])
