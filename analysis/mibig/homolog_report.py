# -*- coding: utf-8 -*-
"""
Run a wider homology search with DIAMOND for MIBIG proteins that are still unmatched, and tier the hits by thresholds.
Output: homolog_report.html
Tiers:
  A >=95% identity and qcov>=80     very likely the same gene
  B 85-95% identity and qcov>=60    strong homology, possibly the same gene/allele or an annotation difference
  C 70-85% identity and qcov>=50    moderate homology, treat with caution
  D <70% or low coverage            should basically not be regarded as the same gene
"""
import os
import csv
import html
import subprocess

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
FAA_DIR = os.path.join(BASE, "faa_files")
MIBIG_FAA_DIR = os.path.join(BASE, "per_BGC_faa")
CSV_PATH = os.path.join(BASE, "plant_BGC_info.csv")
MAP_CSV = os.path.join(FAA_DIR, "faa_species_map.csv")
DIAMOND = os.environ.get("PHYTOBGC_DIAMOND", "diamond")
WORK = os.path.join(os.environ["TEMP"], "diamond_homolog_work")
OUT_HTML = os.path.join(BASE, "homolog_report.html")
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

def fasta_ids(path):
    ids = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return set(ids)

mibig_seq, bgc_prot = {}, {}
for fn in sorted(os.listdir(MIBIG_FAA_DIR)):
    if fn.endswith(".faa"):
        bgc_prot[fn[:-4]] = []
        for pid, seq in parse_faa(os.path.join(MIBIG_FAA_DIR, fn)):
            real = pid.split("|")[-1]
            mibig_seq[real] = seq
            bgc_prot[fn[:-4]].append(real)

prod = {r["BGC_ID"]: r for r in csv.DictReader(open(CSV_PATH, encoding="utf-8-sig", newline=""))}
sp2faa = {r["species"]: r["faa_file"] for r in csv.DictReader(open(MAP_CSV, encoding="utf-8-sig", newline=""))}

# Currently matched set (reusing the previous logic: exact sequence / ID / >=95 blastp)
already = set()
for sp in sp2faa:
    bgc_ids = [b for b in bgc_prot if b in prod and prod[b]["Species"] == sp]
    orig_pids = [p for b in bgc_ids for p in bgc_prot[b]]
    if not orig_pids:
        continue
    faa_ids = fasta_ids(os.path.join(FAA_DIR, sp2faa[sp]))
    faa_nover = {i.split(".")[0] for i in faa_ids}
    wanted_seqs = {mibig_seq[p]: p for p in orig_pids}
    wanted_nover = {p.split(".")[0]: p for p in orig_pids}
    exact, idhit = set(), set()
    cur, buf = None, []
    def flush():
        if cur is None:
            return
        seq = "".join(buf).upper()
        if cur.split(".")[0] in wanted_nover:
            idhit.add(wanted_nover[cur.split(".")[0]])
        mp = wanted_seqs.get(seq)
        if mp:
            exact.add(mp)
    for line in open(os.path.join(FAA_DIR, sp2faa[sp]), encoding="utf-8", errors="replace"):
        line = line.strip()
        if line.startswith(">"):
            flush()
            cur = line[1:].split()[0]
            buf = []
        elif line:
            buf.append(line)
    flush()

    rem = [p for p in orig_pids if p not in exact and p not in idhit]
    if rem:
        qpath = os.path.join(WORK, "q.faa")
        with open(qpath, "w", encoding="utf-8") as fh:
            for p in rem:
                fh.write(f">{p}\n{mibig_seq[p]}\n")
        db = os.path.join(WORK, safe_name(sp))
        subprocess.run([DIAMOND, "makedb", "--in", os.path.join(FAA_DIR, sp2faa[sp]), "-d", db, "--quiet"], check=True, capture_output=True)
        out = os.path.join(WORK, "o.tsv")
        subprocess.run([DIAMOND, "blastp", "-d", db, "-q", qpath, "-o", out, "--id", "70",
                        "--query-cover", "50", "--max-target-seqs", "5",
                        "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "evalue", "bitscore",
                        "--threads", "8", "--quiet"], check=True, capture_output=True)
        blast95 = set()
        for line in open(out, encoding="utf-8"):
            q, s, pi, qc, ev, bs = line.strip().split("\t")
            if float(pi) >= 95 and float(qc) >= 80:
                blast95.add(q)
        for p in orig_pids:
            if p in exact or p in idhit or p in blast95:
                already.add((sp, p))
        for f in (db + ".dmnd", out, qpath):
            if os.path.exists(f):
                os.remove(f)

# Wide search for unmatched proteins
rows = []
counts = {"A": 0, "B": 0, "C": 0, "D": 0, "none": 0}
for sp in sp2faa:
    bgc_ids = [b for b in bgc_prot if b in prod and prod[b]["Species"] == sp]
    for b in bgc_ids:
        rem = [p for p in bgc_prot[b] if (sp, p) not in already]
        if not rem:
            continue
        qpath = os.path.join(WORK, "q2.faa")
        with open(qpath, "w", encoding="utf-8") as fh:
            for p in rem:
                fh.write(f">{p}\n{mibig_seq[p]}\n")
        db = os.path.join(WORK, safe_name(sp))
        subprocess.run([DIAMOND, "makedb", "--in", os.path.join(FAA_DIR, sp2faa[sp]), "-d", db, "--quiet"], check=True, capture_output=True)
        out = os.path.join(WORK, "o2.tsv")
        subprocess.run([DIAMOND, "blastp", "-d", db, "-q", qpath, "-o", out, "--id", "50",
                        "--query-cover", "30", "--max-target-seqs", "5",
                        "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "evalue", "bitscore",
                        "--threads", "8", "--quiet"], check=True, capture_output=True)
        hits = {}
        for line in open(out, encoding="utf-8"):
            q, s, pi, qc, ev, bs = line.strip().split("\t")
            pi, qc, ev, bs = float(pi), float(qc), float(ev), float(bs)
            hits.setdefault(q, []).append((s, pi, qc, ev, bs))
        for p in rem:
            cand = hits.get(p, [])
            if not cand:
                counts["none"] += 1
                rows.append((sp, b, p, None, None, None, None, "D", "no significant homology hit"))
                continue
            s, pi, qc, ev, bs = max(cand, key=lambda x: x[4])
            if pi >= 95 and qc >= 80:
                tier = "A"; note = "very likely the same gene"
            elif pi >= 85 and qc >= 60:
                tier = "B"; note = "strong homology, possibly the same gene or an annotation difference"
            elif pi >= 70 and qc >= 50:
                tier = "C"; note = "moderate homology, treat with caution"
            else:
                tier = "D"; note = "not recommended to regard as the same gene"
            counts[tier] += 1
            rows.append((sp, b, p, s, pi, qc, ev, tier, note))
        for f in (db + ".dmnd", out, qpath):
            if os.path.exists(f):
                os.remove(f)

parts = ["""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Unmatched protein homology report</title>
<style>
body{font-family:"Segoe UI",system-ui,sans-serif;margin:24px;background:#f7f8fa;color:#222}
.summary{display:flex;gap:12px;margin:16px 0;flex-wrap:wrap}
.card{background:#fff;border-radius:8px;padding:12px 20px;box-shadow:0 1px 3px rgba(0,0,0,.08);text-align:center}
.card .num{font-size:26px;font-weight:700}.card .lbl{font-size:12px;color:#666}
.badge{display:inline-block;padding:2px 10px;border-radius:10px;font-size:12px;color:#fff;white-space:nowrap}
.A{background:#2e9e5b}.B{background:#2f6fd6}.C{background:#e08a1e}.D{background:#c94f4f}.none{background:#777}
table{border-collapse:collapse;width:100%;font-size:13px;background:#fff}th{background:#eef1f5;text-align:left;padding:6px 10px;position:sticky;top:0}td{padding:5px 10px;border-top:1px solid #eee}td.id{font-family:Consolas,monospace}
</style></head><body>
<h1>DIAMOND homology report for unmatched proteins</h1>
<div class="summary">"""]
for k in ("A", "B", "C", "D", "none"):
    parts.append(f'<div class="card"><div class="num {k}">{counts[k]}</div><div class="lbl">{k}</div></div>')
parts.append(f'<div class="card"><div class="num">{len(rows)}</div><div class="lbl">Total unmatched proteins</div></div>')
parts.append("""</div>
<table><tr><th>Species</th><th>BGC</th><th>MIBIG protein</th><th>Best-hit proteome ID</th><th>identity</th><th>query coverage</th><th>evalue</th><th>Tier</th><th>Assessment</th></tr>""")
for sp, b, p, s, pi, qc, ev, tier, note in rows:
    evs = f"{ev:.1e}" if ev is not None else "—"
    parts.append(f"<tr><td>{html.escape(sp)}</td><td>{b}</td><td class='id'>{html.escape(p)}</td>"
                 f"<td class='id'>{html.escape(s) if s else '—'}</td>"
                 f"<td>{pi if pi is not None else '—'}</td><td>{qc if qc is not None else '—'}</td>"
                 f"<td>{evs}</td><td><span class='badge {tier}'>{tier}</span></td><td>{note}</td></tr>")
parts.append("</table></body></html>")
with open(OUT_HTML, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts))

print("HTML:", OUT_HTML)
print("A/B/C/D/none =", counts)
