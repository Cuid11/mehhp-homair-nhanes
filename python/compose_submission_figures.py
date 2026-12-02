# -*- coding: utf-8 -*-
"""把重绘后的面板拼成投稿用合并图：
Figure_2 = 森林图(A) + RCS(B) 竖排
Figure_4 = 网络/富集/seed回收/类器官 2x2（Fig5C 裁掉内嵌旧题）
同时输出 Figure_1/3/5 与 Graphical_Abstract 的重命名副本。
输出到 投稿包/figures_final/"""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import shutil

FIGS = Path("nhanes_matrix_out/figs")
OUT = Path("投稿包/figures_final")
OUT.mkdir(parents=True, exist_ok=True)

import matplotlib
FONT = str(Path(matplotlib.__file__).parent / "mpl-data" / "fonts" / "ttf" / "DejaVuSans-Bold.ttf")

def letter_img(size=90):
    return ImageFont.truetype(FONT, size)

def add_letter(img, letter, pad=26):
    img = img.copy()
    d = ImageDraw.Draw(img)
    d.text((pad, pad), letter, font=letter_img(), fill="black")
    return img

def fit_width(img, w):
    r = w / img.width
    return img.resize((w, round(img.height * r)), Image.LANCZOS)

def fit_box(img, w, h, top_strip=110):
    """等比缩放塞进 w×h 白底格子，顶部留 top_strip 高度放面板字母。"""
    r = min(w / img.width, (h - top_strip) / img.height)
    img2 = img.resize((round(img.width * r), round(img.height * r)), Image.LANCZOS)
    cell = Image.new("RGB", (w, h), "white")
    cell.paste(img2, ((w - img2.width) // 2, top_strip))
    return cell

# ---------- Figure 2: forest (A) + RCS (B) ----------
forest = Image.open(FIGS / "Fig2_forest.png").convert("RGB")
rcs = Image.open(FIGS / "Fig3_RCS.png").convert("RGB")
W = 4000
forest = fit_width(forest, W - 120)
rcs_w = round((W - 120) * 0.86)
rcs = fit_width(rcs, rcs_w)
gap = 70
H = forest.height + rcs.height + gap + 40
canvas = Image.new("RGB", (W, H), "white")
canvas.paste(add_letter(forest, "A"), (60, 20))
canvas.paste(add_letter(rcs, "B"), (60 + (W - 120 - rcs.width) // 2, forest.height + gap))
canvas.save(OUT / "Figure_2.png", dpi=(300, 300))
print("Figure_2:", canvas.size)

# ---------- Figure 4: 2x2 机制图 ----------
c5 = Image.open(FIGS / "Fig5C_seed_recovery.png").convert("RGB")
# 裁掉内嵌旧题（顶部约 7%）
c5 = c5.crop((0, int(c5.height * 0.075), c5.width, c5.height))
panels = [
    ("A", Image.open(FIGS / "Fig5A_compound_target_network.png").convert("RGB")),
    ("B", Image.open(FIGS / "Fig5B_enrichment_barplot.png").convert("RGB")),
    ("C", c5),
    ("D", Image.open(FIGS / "Fig5D_GEO_validation.png").convert("RGB")),
]
CW, CH = 2050, 1560
gap4 = 60
canvas4 = Image.new("RGB", (CW * 2 + gap4 + 80, CH * 2 + gap4 + 40), "white")
for k, (letter, im) in enumerate(panels):
    cell = fit_box(im, CW - 120, CH - 40)
    d = ImageDraw.Draw(cell)
    d.text((30, 8), letter, font=letter_img(), fill="black")
    x = 40 + (k % 2) * (CW + gap4)
    y = 20 + (k // 2) * (CH + gap4)
    canvas4.paste(cell, (x, y))
canvas4.save(OUT / "Figure_4.png", dpi=(300, 300))
print("Figure_4:", canvas4.size)

# ---------- 直接重命名的三张 + GA ----------
ren = {"Fig1_flowchart.png": "Figure_1.png",
       "Fig4_qgcomp.png": "Figure_3.png",
       "Fig6_directional_cancellation_concept.png": "Figure_5.png",
       "Graphical_Abstract.png": "Graphical_Abstract.png"}
for src, dst in ren.items():
    shutil.copy(FIGS / src, OUT / dst)
    print("copied", dst)
