# -*- coding: utf-8 -*-
"""Minimal tabix-over-HTTP client to query FinnGen R12 T2D for lead cis-eQTL variants."""
import gzip, io, json, struct, urllib.request, zlib
import pandas as pd

BASE = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
GZ = BASE + "finngen_R12_T2D.gz"
TBI = GZ + ".tbi"

def fetch_range(url, start, end, tries=6):
    import time
    for t in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as e:
            if t == tries - 1:
                raise
            time.sleep(2 + 2 * t)

def parse_tbi(data):
    raw = gzip.decompress(data)
    off = 0
    magic, n_ref, fmt, col_seq, col_beg, col_end, meta_char, line_skip, l_nm = struct.unpack_from("<4s8i", raw, off)
    off += 36
    names = raw[off:off+l_nm].rstrip(b"\x00").decode().split("\x00")
    off += l_nm
    refs = {}
    for nm in names:
        n_bin, = struct.unpack_from("<i", raw, off); off += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack_from("<Ii", raw, off); off += 8
            chunks = []
            for _ in range(n_chunk):
                s, e = struct.unpack_from("<QQ", raw, off); off += 16
                chunks.append((s, e))
            bins[b] = chunks
        n_intv, = struct.unpack_from("<i", raw, off); off += 4 + 8 * n_intv
        refs[nm] = bins
    return refs, (col_seq, col_beg)

def reg2bins(beg, end, min_shift=14, n_lvls=5):
    # tabix: level l (1..5) bin offset = (8**l - 1)//7; bin size = 2**(14+3*(5-l))
    bins = [0]
    for l in range(1, n_lvls + 1):
        shift = 14 + 3 * (n_lvls - l)
        offset = (8 ** l - 1) // 7
        start_bin = offset + (beg >> shift)
        end_bin = offset + ((end - 1) >> shift)
        bins.extend(range(start_bin, end_bin + 1))
    return bins

def voffset(v): return v >> 16, v & 0xFFFF

def query_region(refs, colidx, url, chrom, beg, end):
    bins = refs.get(chrom)
    if bins is None:
        return ""
    col_seq, col_beg = colidx
    chunks = []
    for b in reg2bins(beg, end):
        chunks.extend(bins.get(b, []))
    # merge chunks
    chunks.sort()
    merged = []
    for s, e in chunks:
        if merged and s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1] = (merged[-1][0], e)
        else:
            merged.append((s, e))
    lines = []
    for s, e in merged:
        bs, os_ = voffset(s)
        be, oe = voffset(e)
        data = fetch_range(url, bs, be + 65536)
        # decompress BGZF block by block
        txt_parts = []
        i = 0
        while i + 18 <= len(data):
            if data[i:i+4] != b"\x1f\x8b\x08\x04":
                break
            bsize = struct.unpack_from("<H", data, i + 16)[0] + 1
            block = data[i:i + bsize]
            try:
                txt_parts.append(gzip.decompress(block))
            except Exception:
                break
            i += bsize
        txt = b"".join(txt_parts)
        for line in txt.decode(errors="replace").splitlines():
            f = line.split("\t")
            if len(f) <= max(col_seq, col_beg):
                continue
            if f[col_seq] != chrom:
                continue
            try:
                pos = int(f[col_beg])
            except ValueError:
                continue
            if beg <= pos < end:
                lines.append(line)
    return "\n".join(lines)

# ---- main ----
print("downloading tbi...")
tbi = urllib.request.urlopen(TBI, timeout=60).read()
refs, colidx = parse_tbi(tbi)
colidx = (colidx[0] - 1, colidx[1] - 1)  # tbi column numbers are 1-based
print("refs:", list(refs.keys())[:5], "colidx(0-based):", colidx)

lv = pd.read_csv("nhanes_matrix_out/sensitivity/mr_liver_lead_eqtl.csv")
bl = pd.read_csv("nhanes_matrix_out/sensitivity/mr_blood_lead_eqtl.csv")
leads = pd.concat([lv, bl]).drop_duplicates("variant")
leads = leads[leads.p_beta < 0.05]
print("lead variants to look up:", len(leads))

# parse variant chr_pos_ref_alt
rows = []
for _, r in leads.iterrows():
    chrom = str(r["chromosome"])
    pos = int(r["position"])
    for chrom_q in {chrom, "chr" + chrom}:
        res = query_region(refs, colidx, GZ, chrom_q, pos - 1, pos + 1)
        if res:
            break
    for line in res.splitlines():
        f = line.split("\t")
        rows.append({"gene": r["gene_symbol"], "variant_eqtl": r["variant"],
                     "tissue_hit": chrom_q, "raw": line})
    if not res:
        rows.append({"gene": r["gene_symbol"], "variant_eqtl": r["variant"],
                     "tissue_hit": None, "raw": None})
    print(r["gene_symbol"], r["variant"], "->", "HIT" if res else "miss")

out = pd.DataFrame(rows)
out.to_csv("nhanes_matrix_out/sensitivity/mr_finngen_t2d_raw.csv", index=False)
print("saved", len(out))
