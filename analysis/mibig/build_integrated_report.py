# -*- coding: utf-8 -*-
"""
1) Merge tier A/B homology hits back into species_reference_json
2) Generate the unified integrated report integrated_report.html
Per-gene status:
  same_id     same ID
  same_gene_id_diff  same gene/identical sequence but different ID
  A           tier A same gene (>=95% identity, qcov>=80)
  B           tier B very strong homology (85-95%)
  C           tier C homology (70-85%)
  D/none      tier D or no hit
"""
import os
import csv
import json
import html
import subprocess
from collections import Counter

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
FAA_DIR = os.path.join(BASE, "faa_files")
MIBIG_FAA_DIR = os.path.join(BASE, "per_BGC_faa")
JSON_DIR = os.path.join(BASE, "species_reference_json")
CSV_PATH = os.path.join(BASE, "plant_BGC_info.csv")
MAP_CSV = os.path.join(FAA_DIR, "faa_species_map.csv")
DIAMOND = os.environ.get("PHYTOBGC_DIAMOND", "diamond")
WORK = os.path.join(os.environ["TEMP"], "diamond_integrated_work")
OUT_HTML = os.path.join(BASE, "integrated_report.html")
os.makedirs(WORK, exist_ok=True)

def safe_name(n):
    return n.replace(".", "").replace(" ", "_")

def parse_faa(path):
    recs, cur, buf = [], None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if cur:
                    recs.append((cur, "".join(buf).upper()))
                cur, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if cur:
        recs.append((cur, "".join(buf).upper()))
    return recs

mibig_seq, bgc_prot = {}, {}
for fn in sorted(os.listdir(MIBIG_FAA_DIR)):
    if fn.endswith(".faa"):
        bgc_prot[fn[:-4]] = []
        for pid, seq in parse_faa(os.path.join(MIBIG_FAA_DIR, fn)):
            real = pid.split("|")[-1]
            mibig_seq[real] = seq
            bgc_prot[fn[:-4]].append(real)

prod = {r["BGC_ID"]: r for r in csv.DictReader(open(CSV_PATH, encoding="utf-8-sig", newline=""))}
map_rows = list(csv.DictReader(open(MAP_CSV, encoding="utf-8-sig", newline="")))
sp2faas = {}
for r in map_rows:
    sp2faas.setdefault(r["species"], []).append((r["assembly_acc"], r["faa_file"]))
# Newly added older assemblies (the annotation source of the MIBIG proteins at the time)
NEW_ASM = {"GCA_000151685.2": "Ricinus JCVI_RCG_1.1", "GCA_000510995.2": "Spinach-1.0.3",
           "GCA_001433935.1": "Oryza IRGSP-1.0", "GCF_000005005.1": "Zea B73_RefGen_v3",
           "GCF_000188115.4": "Tomato SL3.0"}
ANA = os.path.join(BASE, "analyzeresults")
TESTED_ASM = {d for d in os.listdir(ANA) if os.path.isdir(os.path.join(ANA, d))}

# MIBIG official source/status summary table
SUMMARY_CSV = os.path.join(os.path.dirname(BASE), "gbk_json_source_summary.csv")
meta = {r["bgc_id"]: r for r in csv.DictReader(open(SUMMARY_CSV, encoding="utf-8-sig", newline=""))}

# ---------- Per species: multi-assembly exact matching + joint wide homology search ----------
all_rows = {}  # species -> [(bgc, compound, [(orig, final, status, pident, qcov, note)])]
json_updates = {}
hit_asm_ct = Counter()   # hit source assembly statistics
def scan_faa(faa_path, asm, wanted_seqs, wanted_nover, exact_hits, id_hits, idmap_asm):
    """Stream-scan one proteome: exact sequence match + prefix ID match + record the header→assembly mapping"""
    cur, buf = None, []
    def flush():
        nonlocal cur, buf
        if cur is None:
            return
        seq = "".join(buf).upper()
        mp = wanted_seqs.get(seq)
        if mp:
            exact_hits.setdefault(mp, (cur, asm))
        if cur.split(".")[0] in wanted_nover:
            id_hits.setdefault(wanted_nover[cur.split(".")[0]], (cur, asm))
    for line in open(faa_path, encoding="utf-8", errors="replace"):
        line = line.strip()
        if line.startswith(">"):
            flush()
            cur = line[1:].split()[0]
            idmap_asm[cur] = asm
            buf = []
        elif line:
            buf.append(line)
    flush()

for sp in sorted(sp2faas):
    faas = sorted(sp2faas[sp], key=lambda x: (x[0] not in TESTED_ASM, x[0]))  # tested assemblies first
    bgc_ids = sorted(b for b in bgc_prot if b in prod and prod[b]["Species"] == sp)
    if not bgc_ids:
        continue
    orig_pids = [p for b in bgc_ids for p in bgc_prot[b]]
    wanted_seqs = {mibig_seq[p]: p for p in orig_pids}
    wanted_nover = {p.split(".")[0]: p for p in orig_pids}

    exact_hits, id_hits, idmap_asm = {}, {}, {}
    for asm, faa in faas:
        scan_faa(os.path.join(FAA_DIR, faa), asm, wanted_seqs, wanted_nover, exact_hits, id_hits, idmap_asm)

    # Proteins not matched by exact methods: build a joint database of all assemblies of this species for a wide search
    rem = [p for p in orig_pids if p not in exact_hits and p not in id_hits]
    blast_best = {}
    if rem:
        qpath = os.path.join(WORK, "q.faa")
        with open(qpath, "w", encoding="utf-8") as fh:
            for p in rem:
                fh.write(f">{p}\n{mibig_seq[p]}\n")
        combined = os.path.join(WORK, safe_name(sp) + "_all.faa")
        with open(combined, "w", encoding="utf-8") as out:
            for asm, faa in faas:
                for line in open(os.path.join(FAA_DIR, faa), encoding="utf-8", errors="replace"):
                    out.write(line if line.endswith("\n") else line + "\n")
        db = os.path.join(WORK, safe_name(sp))
        subprocess.run([DIAMOND, "makedb", "--in", combined, "-d", db, "--quiet"], check=True, capture_output=True)
        out = os.path.join(WORK, "o.tsv")
        subprocess.run([DIAMOND, "blastp", "-d", db, "-q", qpath, "-o", out,
                        "--id", "50", "--query-cover", "30", "--max-target-seqs", "5",
                        "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "evalue", "bitscore",
                        "--threads", "8", "--quiet"], check=True, capture_output=True)
        for line in open(out, encoding="utf-8"):
            q, s, pi, qc, ev, bs = line.strip().split("\t")
            pi, qc, bs = float(pi), float(qc), float(bs)
            if q not in blast_best or bs > blast_best[q][3]:
                blast_best[q] = (s, pi, qc, bs, idmap_asm.get(s, "?"))
        for f in (db + ".dmnd", out, qpath, combined):
            if os.path.exists(f):
                os.remove(f)

    sp_rows = []
    sp_json_updates = {}
    for b in bgc_ids:
        plist = []
        new_ids = []
        for p in bgc_prot[b]:
            if p in exact_hits:
                nid, asm = exact_hits[p]
                tag = f"source assembly {asm}" + (f" [{NEW_ASM[asm]}]" if asm in NEW_ASM else "")
                if nid == p:
                    status = "same_id"
                    note = f"same ID · {tag}"
                else:
                    status = "same_gene_id_diff"
                    note = f"same gene/identical sequence, different ID · {tag}"
                plist.append((p, nid, status, 100.0, 100.0, note))
                new_ids.append(nid)
                hit_asm_ct[asm] += 1
            elif p in id_hits:
                nid, asm = id_hits[p]
                tag = f"source assembly {asm}" + (f" [{NEW_ASM[asm]}]" if asm in NEW_ASM else "")
                status = "same_gene_id_diff"
                note = f"ID match (possibly an annotation update) · {tag}"
                plist.append((p, nid, status, None, None, note))
                new_ids.append(nid)
                hit_asm_ct[asm] += 1
            elif p in blast_best:
                s, pi, qc, bs, asm = blast_best[p]
                tag = f"source assembly {asm}" + (f" [{NEW_ASM[asm]}]" if asm in NEW_ASM else "")
                if pi >= 95 and qc >= 80:
                    status = "A"
                    note = f"tier A same gene · {tag}"
                elif pi >= 85 and qc >= 60:
                    status = "B"
                    note = f"tier B very strong homology · {tag}"
                elif pi >= 70 and qc >= 50:
                    status = "C"
                    note = f"tier C homology · {tag}"
                else:
                    status = "D"
                    note = f"tier D/not recommended to regard as the same gene · {tag}"
                plist.append((p, s, status, pi, qc, note))
                if status in ("A", "B"):
                    new_ids.append(s)
                else:
                    new_ids.append(p)
                if status != "D":
                    hit_asm_ct[asm] += 1
            else:
                plist.append((p, p, "D", None, None, "no hit"))
                new_ids.append(p)
        sp_rows.append((b, prod[b]["Compounds"], plist))
        sp_json_updates[b] = new_ids
    all_rows[sp] = sp_rows
    json_updates[safe_name(sp)] = sp_json_updates

# Persist per-protein match data (including source assembly) for coverage_report_v2
with open(os.path.join(BASE, "protein_match_all.json"), "w", encoding="utf-8") as fh:
    json.dump(all_rows, fh, ensure_ascii=False)

# S. habrochaites has no proteome
for jfn in sorted(os.listdir(JSON_DIR)):
    if jfn.endswith(".json") and jfn[:-5] not in json_updates:
        entries = json.load(open(os.path.join(JSON_DIR, jfn), encoding="utf-8"))
        rows = []
        for e in entries:
            b = e["bgc_id"]
            plist = [(p, p, "D", None, None, "no proteome data") for p in bgc_prot[b]]
            rows.append((b, prod.get(b, {}).get("Compounds", ""), plist))
        all_rows[jfn[:-5].replace("_", " ")] = rows

# ---------- Merge A/B back into JSON ----------
for jfn in sorted(os.listdir(JSON_DIR)):
    if not jfn.endswith(".json"):
        continue
    entries = json.load(open(os.path.join(JSON_DIR, jfn), encoding="utf-8"))
    changed = False
    for e in entries:
        b = e["bgc_id"]
        new_ids = json_updates.get(jfn[:-5], {}).get(b)
        if new_ids is not None and new_ids != e["matched_np_ids"]:
            e["matched_np_ids"] = new_ids
            changed = True
    if changed:
        with open(os.path.join(JSON_DIR, jfn), "w", encoding="utf-8") as fh:
            json.dump(entries, fh, ensure_ascii=False, indent=4)

# ---------- HTML ----------
LBL = {
    "same_id": ("same ID", "s1"),
    "same_gene_id_diff": ("same gene/different ID", "s2"),
    "A": ("tier A same gene", "s3"),
    "B": ("tier B very strong homology", "s4"),
    "C": ("tier C homology", "s5"),
    "D": ("tier D/no hit", "s6"),
}
def badge(st):
    txt, cls = LBL[st]
    return f'<span class="badge {cls}">{txt}</span>'
def fmt(v):
    return f"{v:.1f}%" if v is not None else "—"

def bgc_meta(b):
    m = meta.get(b)
    if not m:
        return '<div class="meta">(no MIBIG summary information)</div>'
    q = m.get("quality") or "unknown"
    qcls = {"high": "q-high", "medium": "q-medium", "questionable": "q-questionable"}.get(q, "q-unknown")
    st = m.get("status") or "—"
    mm = m.get("organism_match")
    mmhtml = f' · source consistency <span class="mm-{mm}">{"consistent" if mm == "yes" else "inconsistent"}</span>' if mm else ""
    loc = m.get("loci_accession") or "—"
    lo, hi = m.get("loci_start") or "", m.get("loci_end") or ""
    locspan = f"{lo}-{hi}" if lo and hi else "—"
    tax = m.get("json_taxonomy") or "—"
    taxid = m.get("ncbi_tax_id") or ""
    taxhtml = f'{html.escape(tax)}<span style="color:#999"> (taxid {taxid})</span>' if taxid else html.escape(tax)
    return (f'<div class="meta">'
            f'<span class="q {qcls}">{q}</span>'
            f'<span class="q st-active">{st}</span> · '
            f'completeness {html.escape(m.get("completeness") or "—")} · '
            f'source {taxhtml}<br>'
            f'loci <span class="id">{html.escape(loc)}</span>:{html.escape(locspan)}{mmhtml}'
            f'</div>')

tot = {k: 0 for k in LBL}
for rows in all_rows.values():
    for _, _, plist in rows:
        for _, _, st, _, _, _ in plist:
            tot[st] += 1
n_prot = sum(tot.values())

parts = ["""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Plant BGC protein integrated report</title>
<style>
body{font-family:"Segoe UI",system-ui,sans-serif;margin:24px;background:#f7f8fa;color:#222}
h1{font-size:22px}.summary{display:flex;gap:12px;margin:16px 0;flex-wrap:wrap}
.card{background:#fff;border-radius:8px;padding:12px 20px;box-shadow:0 1px 3px rgba(0,0,0,.08);text-align:center}
.card .num{font-size:26px;font-weight:700}.card .lbl{font-size:12px;color:#666}
.badge{display:inline-block;padding:2px 10px;border-radius:10px;font-size:12px;color:#fff;white-space:nowrap}
.s1{background:#2e9e5b}.s2{background:#2f6fd6}.s3{background:#1f7a43}.s4{background:#6a5acd}.s5{background:#e08a1e}.s6{background:#c94f4f}
details{background:#fff;border-radius:8px;margin:12px 0;box-shadow:0 1px 3px rgba(0,0,0,.08)}
summary{cursor:pointer;padding:12px 16px;font-weight:600;font-size:15px}
summary .cnt{font-weight:400;color:#666;font-size:13px;margin-left:8px}
table{border-collapse:collapse;width:100%;font-size:13px}
th{background:#eef1f5;text-align:left;padding:6px 10px;position:sticky;top:0}
td{padding:5px 10px;border-top:1px solid #eee}
td.id{font-family:Consolas,monospace}
.bgc{font-weight:600;color:#1a4d8f}.comp{color:#777;font-size:12px}
.meta{color:#555;font-size:12px;margin-top:2px;line-height:1.5}
.meta b{color:#333;font-weight:600}
.q{display:inline-block;padding:0 6px;border-radius:8px;font-size:11px;color:#fff;margin-right:4px}
.q-high{background:#2e9e5b}.q-medium{background:#e0a51e}.q-questionable{background:#c94f4f}.q-unknown{background:#888}
.st-active{background:#2e9e5b}.mm-yes{color:#2e9e5b}.mm-no{color:#c94f4f}
.note{color:#888;font-size:12px;padding:0 16px 12px}
</style></head><body>
<h1>Plant BGC protein integrated report</h1>
<div class="summary">"""]
for st in ("same_id", "same_gene_id_diff", "A", "B", "C", "D"):
    parts.append(f'<div class="card"><div class="num {LBL[st][1]}">{tot[st]}</div><div class="lbl">{LBL[st][0]}</div></div>')
parts.append(f'<div class="card"><div class="num">{n_prot}</div><div class="lbl">Total proteins</div></div>')
parts.append('</div><p class="note">All assemblies of each species (including the 5 newly added older assemblies: Ricinus JCVI_RCG_1.1, Spinach-1.0.3, Oryza IRGSP-1.0, Zea B73_RefGen_v3, Tomato SL3.0) were included in the search; the source assembly of a hit "corresponding proteome ID" is marked in the note column. Tier A/B hits have been merged back into species_reference_json; tier C/D hits are not merged and only the original ID is kept. Report generated by build_integrated_report.py.</p>')

n_new = sum(v for k, v in hit_asm_ct.items() if k in NEW_ASM)
if hit_asm_ct:
    parts.append("<p class='note'><b>Hit source assembly distribution</b>: " +
                 " · ".join(f"{k}{'[' + NEW_ASM[k] + ']' if k in NEW_ASM else ''} {v}" for k, v in sorted(hit_asm_ct.items(), key=lambda x: -x[1])) +
                 f"; of which <b>{n_new}</b> proteins were hit in the newly added assemblies.</p>")

for sp, rows in all_rows.items():
    cnt = {k: 0 for k in LBL}
    for _, _, plist in rows:
        for _, _, st, _, _, _ in plist:
            cnt[st] += 1
    n = sum(cnt.values())
    parts.append(f'<details><summary>{html.escape(sp)}<span class="cnt">{len(rows)} BGC / {n} proteins | same ID {cnt["same_id"]} · same gene/different ID {cnt["same_gene_id_diff"]} · A {cnt["A"]} · B {cnt["B"]} · C {cnt["C"]} · D/none {cnt["D"]}</span></summary>')
    parts.append('<table><tr><th>BGC (with MIBIG source/status)</th><th>Product</th><th>MIBIG protein</th><th>Corresponding proteome ID</th><th>identity</th><th>query coverage</th><th>Verdict</th><th>Note</th></tr>')
    for b, comp, plist in rows:
        for i, (orig, final, st, pi, qc, note) in enumerate(plist):
            bcell = (f'<span class="bgc">{b}</span> {bgc_meta(b)}<br><span class="comp">{html.escape(comp[:60])}</span>' if i == 0 else '')
            final_disp = final if final != orig else f'{final} (unchanged)'
            parts.append(f'<tr><td>{bcell}</td><td class="id">{orig}</td><td class="id">{html.escape(final_disp)}</td>'
                         f'<td>{fmt(pi)}</td><td>{fmt(qc)}</td><td>{badge(st)}</td><td>{note}</td></tr>')
    parts.append('</table></details>')

parts.append('</body></html>')
with open(OUT_HTML, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts))

print("HTML:", OUT_HTML)
print("A/B merged back into JSON")
print("totals:", tot)
print("hit-asm:", dict(sorted(hit_asm_ct.items(), key=lambda x: -x[1])))
print("new-asm rescues:", sum(v for k, v in hit_asm_ct.items() if k in NEW_ASM))
