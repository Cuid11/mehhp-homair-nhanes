# -*- coding: utf-8 -*-
"""按 PMID 从 NCBI E-utilities 抓取完整字段，统一重建 Vancouver 格式参考文献。
格式: Author1 AB, Author2 CD, ..., Author6 EF, et al. Title. Journal. Year;Vol(Issue):Pages. PMID: xxx
无 PMID 的条目（NeurIPS/网页/R 等）保持原样。输出写入两个手稿 md。"""
import json, re, time, urllib.request, urllib.parse

PATHS = [r"nhanes_matrix_out\manuscript_draft_v3.md", r"投稿包_源文件存档\manuscript_v3_源文件.md"]

t = open(PATHS[0], encoding="utf-8").read()
refs_sec = t.split("## References")[1]
tail_marker = "## "
tail = refs_sec.split("## ")[0] if "## " in refs_sec else refs_sec

lines = {}
for m in re.finditer(r"^(\d+)\.\s(.+?)(?=^\d+\.\s|\Z)", tail, re.M | re.S):
    n = int(m.group(1))
    lines[n] = " ".join(m.group(2).split())  # 折行合并

pmids = {}
for n, txt in lines.items():
    m = re.search(r"PMID:\s*(\d+)", txt)
    if m:
        pmids[n] = m.group(1)
print("总条目:", len(lines), "| 带 PMID:", len(pmids))

# 分批 esummary
ids = ",".join(pmids.values())
meta = {}
B = 100
id_list = list(pmids.values())
for i in range(0, len(id_list), B):
    chunk = ",".join(id_list[i:i+B])
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
           "db=pubmed&retmode=json&id=" + chunk)
    with urllib.request.urlopen(url, timeout=60) as r:
        d = json.loads(r.read())
    for pid in d["result"]["uids"]:
        meta[pid] = d["result"][pid]
    time.sleep(0.4)
print("抓取成功:", len(meta))

def fmt_authors(auths):
    names = [a["name"] for a in auths if a.get("authtype", "Author") == "Author"]
    # 集体作者（authtype=CollectiveName）单独保留
    collectives = [a["name"] for a in auths if a.get("authtype") == "CollectiveName"]
    if not names and collectives:
        return collectives[0]
    if collectives and collectives[0] not in names:
        names = names + collectives
    if len(names) > 6:
        return ", ".join(names[:6]) + ", et al."
    return ", ".join(names)

def full_pages(p):
    if not p or "-" not in p:
        return p
    s, e = p.split("-", 1)
    if len(e) < len(s):
        e = s[:len(s) - len(e)] + e
    return f"{s}-{e}"

new_refs = {}
skipped = []
for n, txt in lines.items():
    pid = pmids.get(n)
    if not pid or pid not in meta:
        new_refs[n] = txt
        skipped.append(n)
        continue
    m = meta[pid]
    auths = fmt_authors(m.get("authors", [])).rstrip(".")
    title = m.get("title", "").rstrip().rstrip(".")
    jrnl = m.get("source", "")
    year = (m.get("pubdate", "")[:4])
    vol = m.get("volume", "")
    issue = m.get("issue", "")
    pages = full_pages(m.get("pages", ""))
    cite = f"{auths}. {title}. {jrnl}. {year}"
    if vol:
        cite += f";{vol}"
        if issue:
            cite += f"({issue})"
        if pages:
            cite += f":{pages}"
    elif pages:
        cite += f":{pages}"
    cite += f". PMID: {pid}"
    new_refs[n] = cite

print("保持原样(无PMID):", skipped)
for n in sorted(new_refs):
    print(f"{n}. {new_refs[n][:110]}")

# 回写两个 md
block = "\n\n".join(f"{n}. {new_refs[n]}" for n in sorted(new_refs))
for path in PATHS:
    t = open(path, encoding="utf-8").read()
    head, rest = t.split("## References", 1)
    parts = rest.split("## ", 1)
    new_tail = ("## " + parts[1]) if len(parts) > 1 else ""
    out = head + "## References\n\n" + block + "\n\n" + new_tail.rstrip("\n") + "\n"
    open(path, "w", encoding="utf-8").write(out)
    print("written", path)
