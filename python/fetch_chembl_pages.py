# -*- coding: utf-8 -*-
"""Paginate ChEMBL activities for DEHP, save all pages."""
import ast, json, subprocess, sys, time

TOOL = r"D:/KimiData/daimon-share/daimon/runtime/kimi-code/home/plugins/managed/chembl/scripts/chembl_tool.py"

def call(params):
    out = subprocess.run(
        [sys.executable, TOOL, "call", "--api-name", "chembl_activities",
         "--params-json", json.dumps(params)],
        capture_output=True, text=True, encoding="utf-8", errors="replace").stdout
    # find first '{'
    i = out.find("{'type'")
    if i < 0:
        i = out.find('{"type"')
    outer = ast.literal_eval(out[i:])
    inner = json.loads(outer["text"])
    return json.loads(inner["data_preview"])

# probe total
d = call({"molecule_chembl_id": "CHEMBL402794", "limit": 1})
total = d["page_meta"]["total_count"]
print("DEHP total activities:", total)

all_acts = []
offset = 0
page = 8  # small pages to stay under 50k preview cap
while offset < total:
    d = call({"molecule_chembl_id": "CHEMBL402794", "limit": page, "offset": offset})
    acts = d.get("activities", [])
    if not acts:
        print("empty page at", offset); break
    all_acts.extend(acts)
    offset += len(acts)
    print(f"fetched {offset}/{total}")
    time.sleep(0.5)

json.dump(all_acts, open("nhanes_cache/chembl_DEHP_activities_full.json", "w", encoding="utf-8"))
print("saved", len(all_acts))
