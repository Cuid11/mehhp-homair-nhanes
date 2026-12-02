# -*- coding: utf-8 -*-
"""Vancouver 顺序重编号：按正文（Figure Legends 之前的主文本）首次出现顺序重排 1-72，
同步改写正文引用、重排文献表，并联动修正 SI 与 Table 4 中的引用。"""
import re

MS = r"nhanes_matrix_out\manuscript_draft_v3.md"
MS2 = r"投稿包_源文件存档\manuscript_v3_源文件.md"
SI = r"投稿包_源文件存档\Supplementary_Materials.md"
T4A = r"投稿包_源文件存档\tables\Table4_evidence_grading.md"
T4B = r"nhanes_matrix_out\Table4_evidence_grading.md"

CITE = re.compile(r"\[([\d,\s–\-]+)\]")

def expand(inner):
    nums = []
    for part in re.split(r"[,\s]+", inner):
        if not part:
            continue
        if "–" in part or ("-" in part and part.strip("-").isdigit() is False and part.count("-") == 1):
            a, b = re.split(r"[–\-]", part)
            nums.extend(range(int(a), int(b) + 1))
        elif part.isdigit():
            nums.append(int(part))
    return nums

t = open(MS, encoding="utf-8").read()
head, refs_and_tail = t.split("## References", 1)
main = head.split("## Figure Legends")[0]
legends = head.split("## Figure Legends")[1] if "## Figure Legends" in head else ""

# 1) 主文本首次出现顺序
order, seen = [], set()
for m in CITE.finditer(main):
    for n in expand(m.group(1)):
        if n not in seen:
            seen.add(n); order.append(n)
print("主文本引用条数:", len(seen))

# 图注独占引用检查
leg_only = set()
for m in CITE.finditer(legends):
    for n in expand(m.group(1)):
        if n not in seen:
            leg_only.add(n)
print("仅出现在图注的引用:", sorted(leg_only))
assert len(seen) == 72 and not leg_only, "有文献未被主文本引用或仅见于图注，需人工处理"

old2new = {old: i + 1 for i, old in enumerate(order)}
assert sorted(old2new) == list(range(1, 73))

def remap_text(text):
    def rep(m):
        nums = [old2new[n] for n in expand(m.group(1))]
        return "[" + ",".join(str(n) for n in sorted(set(nums))) + "]"
    return CITE.sub(rep, text)

# 2) 解析旧文献表
refs_tail = refs_and_tail.split("## ", 1)
refs_block = refs_tail[0]
tail = ("## " + refs_tail[1]) if len(refs_tail) > 1 else ""
old_refs = {}
for m in re.finditer(r"^(\d+)\.\s(.+?)(?=^\d+\.\s|\Z)", refs_block, re.M | re.S):
    old_refs[int(m.group(1))] = " ".join(m.group(2).split())
assert len(old_refs) == 72

# 3) 新文献表：新号 -> 旧内容
new_refs = {old2new[o]: txt for o, txt in old_refs.items()}
new_block = "\n\n".join(f"{n}. {new_refs[n]}" for n in range(1, 73))

# 4) 改写手稿（正文引用 + 文献表）
for path in (MS, MS2):
    tx = open(path, encoding="utf-8").read()
    h, rt = tx.split("## References", 1)
    t2 = remap_text(h) + "## References\n\n" + new_block + "\n\n" + tail.rstrip("\n") + "\n"
    open(path, "w", encoding="utf-8").write(t2)
    print("written", path)

# 5) 联动 SI 与 Table 4
for path in (SI, T4A, T4B):
    tx = open(path, encoding="utf-8").read()
    t2 = remap_text(tx)
    open(path, "w", encoding="utf-8").write(t2)
    print("remapped", path)

# 6) 验证：新文本中首次出现顺序应严格 1..72
t = open(MS, encoding="utf-8").read()
main2 = t.split("## References")[0].split("## Figure Legends")[0]
order2, seen2 = [], set()
for m in CITE.finditer(main2):
    for n in expand(m.group(1)):
        if n not in seen2:
            seen2.add(n); order2.append(n)
print("重排后首次出现顺序正确:", order2 == list(range(1, 73)))
