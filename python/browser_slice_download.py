# -*- coding: utf-8 -*-
"""Download GSE160826_gene_fpkm.xls.gz through the browser via XHR Range slices."""
import base64, os, time, requests

TOTAL = 4666696
SLICE = 65536  # 64 KB
OUT = "nhanes_cache/GSE160826_gene_fpkm_browser.xls.gz"
SESS = "gse160826-dl"
URL = "http://127.0.0.1:10086/command"

CODE_TMPL = """(async ()=>{
  function xhrRange(url, start, end){
    return new Promise((res, rej)=>{
      const x = new XMLHttpRequest();
      x.open('GET', url);
      x.setRequestHeader('Range', `bytes=${start}-${end}`);
      x.responseType = 'arraybuffer';
      x.onload = ()=>{
        const u8 = new Uint8Array(x.response);
        let bin = '';
        const CH = 0x8000;
        for (let i=0;i<u8.length;i+=CH) bin += String.fromCharCode.apply(null, u8.subarray(i,i+CH));
        res({status:x.status, b64: btoa(bin)});
      };
      x.onerror = ()=>rej(new Error('xhr error'));
      x.timeout = 30000;
      x.ontimeout = ()=>rej(new Error('xhr timeout'));
      x.send();
    });
  }
  try{ return await xhrRange('GSE160826_gene_fpkm.xls.gz', %d, %d); }
  catch(e){ return {error: String(e)}; }
})()"""

os.makedirs("nhanes_cache", exist_ok=True)
parts = []
n_slices = (TOTAL + SLICE - 1) // SLICE
for i in range(n_slices):
    s, e = i * SLICE, min(TOTAL - 1, (i + 1) * SLICE - 1)
    ok = False
    for attempt in range(8):
        try:
            r = requests.post(URL, json={"action": "evaluate",
                                         "args": {"code": CODE_TMPL % (s, e), "await": True},
                                         "session": SESS}, timeout=150)
            v = r.json()["data"]["value"]
            if "b64" in v:
                parts.append(base64.b64decode(v["b64"]))
                print(f"slice {i+1}/{n_slices} ok ({len(parts[-1])} B)", flush=True)
                ok = True
                break
            print(f"slice {i} attempt {attempt}: {v}", flush=True)
        except Exception as ex:
            print(f"slice {i} attempt {attempt} exc: {ex}", flush=True)
        time.sleep(3)
    if not ok:
        print("FAILED at slice", i)
        raise SystemExit(1)

data = b"".join(parts)
assert len(data) == TOTAL, f"size mismatch {len(data)} vs {TOTAL}"
with open(OUT, "wb") as f:
    f.write(data)
print("SAVED", OUT, len(data))

# verify gzip integrity
import gzip
with gzip.open(OUT, "rt", errors="replace") as fh:
    head = [fh.readline() for _ in range(3)]
print("gzip OK, first lines:")
for h in head:
    print(h[:200])
