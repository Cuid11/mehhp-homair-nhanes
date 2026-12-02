# -*- coding: utf-8 -*-
"""manuscript_draft_v3.md -> Word 投稿排版版
排版规范（按用户要求）：
- 标题全部用 Normal 段落 + 手动加粗/字号，禁用内置 Heading 1-4 / Title 样式
  （无折叠三角、无标题前小方块、无 Title 蓝色边线、无段落级大纲折叠）
- 参考文献 [n] 悬挂缩进：换行文字与正文对齐，[n] 序号外凸
- 正文段落首行不缩进；正文双倍行距 + 连续行号（EI 投稿要求）；表格单倍行距、无底纹
- Table 1/2 以真表格嵌入（表内段落同规范）
"""
import re
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = r"D:\投稿\网络毒理学\网络毒理学\nhanes_matrix_out"
OUT = BASE + r"\manuscript_v3_EI投稿排版.docx"

doc = Document()

# ---------- 全局 Normal 样式 ----------
normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(12)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
pf = normal.paragraph_format
pf.space_after = Pt(0)

# 页边距
sec = doc.sections[0]
sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Cm(2.54)

# 连续行号
sectPr = sec._sectPr
ln = OxmlElement("w:lnNumType")
ln.set(qn("w:countBy"), "1"); ln.set(qn("w:start"), "0")
ln.set(qn("w:distance"), "240"); ln.set(qn("w:restart"), "continuous")
sectPr.append(ln)

# 页眉页脚
hdr = sec.header.paragraphs[0]
hdr.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = hdr.add_run("MEHHP and early insulin resistance in non-diabetic adults (NHANES 2011–2018)")
r.font.size = Pt(9); r.font.name = "Times New Roman"
ftr = sec.footer.paragraphs[0]
ftr.alignment = WD_ALIGN_PARAGRAPH.CENTER
fld = OxmlElement("w:fldSimple"); fld.set(qn("w:instr"), " PAGE ")
ftr._p.append(fld)

# ---------- 样式 helper ----------
def add_runs(p, text, base_bold=False, base_italic=False, size=None, color=None):
    """解析 **bold** 与 *italic* 标记为 run。"""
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
        if color: r.font.color.rgb = color

def para(text, size=12, bold=False, italic=False, align=None, double=True,
         space_before=0, space_after=0, color=None, first_indent=None,
         left_indent=None, hanging=None, keep_next=False, raw=False):
    p = doc.add_paragraph()  # 默认 Normal 样式 —— 无大纲级别、无折叠
    f = p.paragraph_format
    f.space_before = Pt(space_before); f.space_after = Pt(space_after)
    if double:
        f.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    else:
        f.line_spacing = 1.15
    if align is not None:
        p.alignment = align
    if first_indent is not None:
        f.first_line_indent = first_indent
    if left_indent is not None:
        f.left_indent = left_indent
    if hanging is not None:
        f.left_indent = hanging
        f.first_line_indent = -hanging
    # keep_next 不再设置 keep_with_next：它会在 Word 中显示小方块标记
    if raw:
        r = p.add_run(text)
        r.bold = bold; r.italic = italic
        r.font.size = Pt(size)
        if color: r.font.color.rgb = color
    else:
        add_runs(p, text, base_bold=bold, base_italic=italic, size=Pt(size), color=color)
    return p

DARK = RGBColor(0x1A, 0x1A, 0x1A)
GREY = RGBColor(0x59, 0x59, 0x59)
MARK = RGBColor(0x7A, 0x1F, 0x1F)   # 编辑部注记暗红

def h1(t):
    return para(t, size=15, bold=True, space_before=18, space_after=6,
                color=DARK, double=False, keep_next=True)

def h2(t):
    return para(t, size=13, bold=True, space_before=12, space_after=4,
                color=DARK, double=False, keep_next=True)

def set_cell_borders(tbl):
    tblPr = tbl._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement(f"w:{edge}")
        e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "4")
        e.set(qn("w:color"), "999999")
        borders.append(e)
    tblPr.append(borders)

def shade(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    sh = OxmlElement("w:shd")
    sh.set(qn("w:val"), "clear"); sh.set(qn("w:fill"), fill)
    tcPr.append(sh)

def repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    th = OxmlElement("w:tblHeader"); th.set(qn("w:val"), "true")
    trPr.append(th)

def md_table(path, font_size=9, header_fill="EEF3F6"):
    """把 md 表格文件转为 Word 表格。"""
    lines = [l.strip() for l in open(path, encoding="utf-8") if l.strip().startswith("|")]
    rows = [[c.strip() for c in l.strip("|").split("|")] for l in lines]
    rows = [r for r in rows if not all(set(c) <= set("-: ") for c in r)]  # 去分隔行
    ncol = max(len(r) for r in rows)
    tbl = doc.add_table(rows=len(rows), cols=ncol)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_cell_borders(tbl)
    for i, row in enumerate(rows):
        for j in range(ncol):
            cell = tbl.cell(i, j)
            cp = cell.paragraphs[0]
            cp.paragraph_format.line_spacing = 1.0
            cp.paragraph_format.space_after = Pt(2)
            txt = row[j] if j < len(row) else ""
            add_runs(cp, txt, size=Pt(font_size))
            for rr in cp.runs:
                rr.font.name = "Times New Roman"
                rr._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
            if i == 0:
                for rr in cp.runs:
                    rr.bold = True
    repeat_header(tbl.rows[0])
    return tbl

# ---------- 标题页 ----------
para("Multi-class endocrine-disrupting chemical exposure and early glucose "
     "dysregulation in non-diabetic US adults: mixture analysis of NHANES "
     "2011–2018 prioritizes the DEHP oxidative metabolite MEHHP",
     size=16, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=12, double=False)
para("Dong Cui a,†, Xiangyu Ma b,†, Jingbin Zhang a, Yuan Kong a,*, Hao Yu a,*",
     size=12, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8, double=False, raw=True)
para("a Department of Endocrinology, General Hospital of Northern Theater Command, Shenyang, Liaoning, China",
     size=10, italic=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2, color=GREY, double=False)
para("b Department of Orthopedics, General Hospital of Northern Theater Command, Shenyang, Liaoning, China",
     size=10, italic=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8, color=GREY, double=False)
para("† Dong Cui and Xiangyu Ma contributed equally to this work (co-first authors).",
     size=9, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2, color=GREY, double=False)
para("* Corresponding authors: Hao Yu (yuhao198005@sina.com); Yuan Kong (17790992168@163.com).",
     size=9, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2, color=GREY, double=False, raw=True)
para("ORCID: Dong Cui 0009-0008-5224-0272; Xiangyu Ma 0000-0003-0140-0228; Jingbin Zhang 0009-0001-3794-7770; "
     "Yuan Kong 0009-0008-7397-4208; Hao Yu 0009-0003-2323-1901.",
     size=9, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=18, color=GREY, double=False, raw=True)

# ---------- 解析 v3 md ----------
skip_title = True
in_refs = False
lines = open(BASE + r"\manuscript_draft_v3.md", encoding="utf-8").read().splitlines()
# 跳过 md 头部（标题、作者块、投稿前注记）：作者信息已在上方标题页排版
while lines and not lines[0].strip().startswith("## "):
    lines.pop(0)

i = 0
while i < len(lines):
    line = lines[i]
    s = line.strip()

    if s.startswith("# "):           # 文件名标题行跳过（已单独排版）
        i += 1; continue
    if not s or s == "---":
        i += 1; continue

    if s.startswith("## "):
        t = s[3:].strip()
        in_refs = t.startswith("References")
        h1(t)
        i += 1; continue
    if s.startswith("### "):
        h2(s[4:].strip()); i += 1; continue

    if s.startswith(">"):            # 注记块
        para(s.lstrip("> ").strip(), size=9, italic=True, color=GREY,
             double=False, space_after=2)
        i += 1; continue

    if s.startswith("|"):            # md 表格（v3 内一般无，防御性处理）
        block = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            block.append(lines[i]); i += 1
        continue

    if s.startswith("- [ ]"):
        para("☐ " + s[5:].strip(), size=11, double=False, space_after=2,
             left_indent=Cm(0.5))
        i += 1; continue
    if s.startswith("- "):
        para("– " + s[2:].strip(), size=11, double=False, space_after=2,
             left_indent=Cm(0.5))
        i += 1; continue

    if in_refs and re.match(r"^\d+\.\s", s):   # 参考文献：[n] 悬挂缩进，双倍行距
        s = re.sub(r"^(\d+)\.\s", r"[\1] ", s)
        para(s, size=11, double=True, space_after=6,
             hanging=Cm(0.95))
        i += 1; continue

    if s.startswith("**[Para") or s.startswith("**[结论句"):
        para(s, size=10, bold=True, color=MARK, double=False,
             space_before=6, space_after=2, keep_next=True)
        i += 1; continue

    if s.startswith("**Figure"):
        para(s, size=11, bold=True, space_before=10, space_after=2,
             keep_next=True, double=True)
        i += 1; continue

    if s.startswith("(~300 words)"):
        para(s, size=10, italic=True, color=GREY, double=False, space_after=2)
        i += 1; continue

    # 普通正文段落（首行不缩进）
    para(s, size=12, space_after=6)
    i += 1

# ---------- 嵌入真实表格 ----------
h1("Tables")

para("Table 1. Baseline characteristics of 2,254 non-diabetic adults by HOMA-IR status (NHANES 2011–2018).",
     size=11, bold=True, space_before=8, space_after=4, keep_next=True, double=False)
md_table(BASE + r"\Table1_baseline.md", font_size=9)
para("Survey-weighted means (SD) or unweighted n (weighted %); eight-year fasting-subsample weights. "
     "P values from survey-weighted models (svyglm for continuous; svychisq for categorical).",
     size=9, italic=True, color=GREY, space_before=4, space_after=14, double=False)

para("Table 2. Detection rates and single-exposure associations of 27 EDCs with log-HOMA-IR.",
     size=11, bold=True, space_before=8, space_after=4, keep_next=True, double=False)
md_table(BASE + r"\Table2_detection_single_exposure.md", font_size=8)
para("* DEHP metabolite. † Detection rate <70% (also modelled as detected/undetected in sensitivity analyses). "
     "MHNCH detection derived from the LOD/√2 imputation plateau (LLOD=0.4 ng/mL). "
     "β per 1-unit increase in log-transformed exposure; survey-weighted estimates adjusted for age, sex, "
     "race/ethnicity, PIR, education, BMI, log urinary creatinine, survey cycle. "
     "FDR q within chemical class (BH).",
     size=9, italic=True, color=GREY, space_before=4, space_after=14, double=False)

para("Table 3. DEHP-family exposure prioritization summary.",
     size=11, bold=True, space_before=8, space_after=4, keep_next=True, double=False)
md_table(BASE + r"\Table3_priority_summary_EN.md", font_size=9)
para("Single-exposure β per log-unit (survey-weighted); RCS dose–response P values from restricted cubic splines; "
     "directional weights from unweighted quantile g-computation (B=1,000). † Detection <70%.",
     size=9, italic=True, color=GREY, space_before=4, space_after=14, double=False)

para("Table 4. Explicit grading of the evidence layers.",
     size=11, bold=True, space_before=8, space_after=4, keep_next=True, double=False)
md_table(BASE + r"\Table4_evidence_grading.md", font_size=9)
para("Grades reflect the strength of inference each layer supports, as discussed in the Discussion.",
     size=9, italic=True, color=GREY, space_before=4, space_after=14, double=False)

doc.save(OUT)
print("saved", OUT)
