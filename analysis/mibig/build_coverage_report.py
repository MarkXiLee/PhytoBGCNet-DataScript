# -*- coding: utf-8 -*-
"""
BGC-level prediction coverage evaluation (excluding gold-standard BGCs that contain D-tier / no-hit proteins)
Inputs:
  analyzeresults/<assembly>/final_bgc_predictions.csv   predicted clusters
  per_BGC_faa/*.faa                                      gold-standard proteins
  faa_files/*.faa + faa_species_map.csv                   species proteomes
  plant_BGC_info.csv                                     product/class
Procedure:
  1) Rebuild the match tier of each gold-standard protein (same ID / updated ID / A / B / C / D) — same logic as build_integrated_report.py, cached in protein_tiers.json
  2) Exclude BGCs containing D-tier / no-hit proteins (and BGCs with no mapped gene); the rest form the evaluable set
  3) Compute gene coverage / BGC hit rate (>=1 gene) / cluster recovery rate (>=50% of genes in the same cluster) / product accuracy
Output: coverage_report.html
"""
import os
import csv
import json
import html
import re
import subprocess
from collections import Counter

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
FAA_DIR = os.path.join(BASE, "faa_files")
MIBIG_FAA_DIR = os.path.join(BASE, "per_BGC_faa")
CSV_PATH = os.path.join(BASE, "plant_BGC_info.csv")
MAP_CSV = os.path.join(FAA_DIR, "faa_species_map.csv")
ANA = os.path.join(BASE, "analyzeresults")
DIAMOND = os.environ.get("PHYTOBGC_DIAMOND", "diamond")
WORK = os.path.join(os.environ["TEMP"], "cov_eval_work")
TIER_CACHE = os.path.join(BASE, "protein_tiers.json")
OUT_HTML = os.path.join(BASE, "coverage_report.html")
CACHE_VERSION = "v2"   # v2: C-tier genes are also mapped to the best-hit ID in the proteome
TIER_GROUP = {"same_id": "A", "same_gene_id_diff": "A", "A": "A", "B": "B", "C": "C", "D": "D"}
MAPPED_TIERS = ("A", "B", "C")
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

# ---------- Load gold standard ----------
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
asm2sp = {r["assembly_acc"]: r["species"] for r in map_rows}
sp2faa = {r["species"]: r["faa_file"] for r in map_rows}

# ---------- CD-HIT training-set homology data (test BGC vs Stage1/Stage3 training sets) ----------
CDHIT_MD = os.path.join(BASE, "cd-hit-result", "results_all_stages", "identity.md")

def parse_cdhit():
    out = {}
    sec = None
    for line in open(CDHIT_MD, encoding="utf-8"):
        if line.startswith("### Stage1"):
            sec = "s1"
        elif line.startswith("### Stage3"):
            sec = "s3"
        elif line.startswith("## "):
            sec = None
        m = re.match(r"^\|\s*(BGC\d{7}\.\d+)\s*\|", line)
        if m and sec:
            parts = [p.strip() for p in line.strip().strip("|").split("|")]
            try:
                bgc = parts[0].split(".")[0]
                mx = float(parts[2].rstrip("%"))
                avg = float(parts[3].rstrip("%"))
                cov = parts[4]
                best = "|".join(parts[5:]) if len(parts) > 5 else ""
            except (IndexError, ValueError):
                continue
            d = out.setdefault(bgc, {})
            d[f"{sec}_max"] = mx
            d[f"{sec}_avg"] = avg
            d[f"{sec}_cov"] = cov
            d[f"{sec}_best"] = best
    for d in out.values():
        mx = max(d.get("s1_max", 0), d.get("s3_max", 0))
        d["level"] = "leak" if mx > 95 else ("high" if mx >= 80 else ("mod" if mx >= 70 else "low"))
    return out

cdhit = parse_cdhit() if os.path.exists(CDHIT_MD) else {}
print("cd-hit parsed:", len(cdhit), "BGCs")

# ---------- stage1 coarse-screen detected gene set (analyzeresults/<asm>/stage1/predicted_bgc_genes.fasta) ----------
_stage1_cache = {}

def load_stage1(asm):
    if asm not in _stage1_cache:
        p = os.path.join(BASE, "analyzeresults", asm, "stage1", "predicted_bgc_genes.fasta")
        ids = set()
        if os.path.exists(p):
            for line in open(p):
                if line.startswith(">"):
                    ids.add(line[1:].split()[0])
        _stage1_cache[asm] = ids
    return _stage1_cache[asm]

tested_asm = sorted(d for d in os.listdir(ANA)
                    if os.path.exists(os.path.join(ANA, d, "final_bgc_predictions.csv")) and d in asm2sp)
tested_sp = {asm2sp[d] for d in tested_asm}
need_bgcs = [b for b in bgc_prot if prod.get(b, {}).get("Species") in tested_sp]

# ---------- Phase 1: tier reconstruction ----------
tiers = None
if os.path.exists(TIER_CACHE):
    try:
        cache = json.load(open(TIER_CACHE, encoding="utf-8"))
        if cache.get("version") == CACHE_VERSION and all(b in cache["tiers"] for b in need_bgcs):
            tiers = {b: cache["tiers"][b] for b in need_bgcs}
            print("tier cache loaded:", TIER_CACHE)
    except Exception:
        tiers = None

if tiers is None:
    tiers = {}
    for sp in sorted(tested_sp):
        print("matching:", sp, flush=True)
        bgcs = [b for b in bgc_prot if prod.get(b, {}).get("Species") == sp]
        orig_pids = [p for b in bgcs for p in bgc_prot[b]]
        wanted_seqs = {mibig_seq[p]: p for p in orig_pids}
        wanted_nover = {p.split(".")[0]: p for p in orig_pids}

        exact_hits, id_hits = {}, {}
        _cur, _buf = [None], [[]]
        def _flush():
            if _cur[0] is None:
                return
            seq = "".join(_buf[0]).upper()
            nv = _cur[0].split(".")[0]
            if nv in wanted_nover:
                id_hits.setdefault(wanted_nover[nv], _cur[0])
            mp = wanted_seqs.get(seq)
            if mp:
                exact_hits.setdefault(mp, _cur[0])
        with open(os.path.join(FAA_DIR, sp2faa[sp]), encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    _flush()
                    _cur[0] = line[1:].split()[0]
                    _buf[0] = []
                elif line:
                    _buf[0].append(line)
            _flush()

        rem = [p for p in orig_pids if p not in exact_hits and p not in id_hits]
        blast_best = {}
        if rem:
            qpath = os.path.join(WORK, "q.faa")
            with open(qpath, "w", encoding="utf-8") as fh:
                for p in rem:
                    fh.write(f">{p}\n{mibig_seq[p]}\n")
            db = os.path.join(WORK, safe_name(sp))
            subprocess.run([DIAMOND, "makedb", "--in", os.path.join(FAA_DIR, sp2faa[sp]), "-d", db, "--quiet"],
                           check=True, capture_output=True)
            out = os.path.join(WORK, "o.tsv")
            subprocess.run([DIAMOND, "blastp", "-d", db, "-q", qpath, "-o", out,
                            "--id", "50", "--query-cover", "30", "--max-target-seqs", "5",
                            "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "evalue", "bitscore",
                            "--threads", "8", "--quiet"], check=True, capture_output=True)
            for line in open(out, encoding="utf-8"):
                q, s, pi, qc, ev, bs = line.strip().split("\t")
                pi, qc, bs = float(pi), float(qc), float(bs)
                if q not in blast_best or bs > blast_best[q][2]:
                    blast_best[q] = (s, pi, qc, bs)
            for f in (db + ".dmnd", out, qpath):
                if os.path.exists(f):
                    os.remove(f)

        for b in bgcs:
            plist = []
            for p in bgc_prot[b]:
                if p in exact_hits:
                    nid = exact_hits[p]
                    tier = "same_id" if nid == p else "same_gene_id_diff"
                    plist.append({"orig": p, "mapped": nid, "tier": tier,
                                  "pident": 100.0 if tier == "same_id" else None, "qcov": 100.0 if tier == "same_id" else None})
                elif p in id_hits:
                    plist.append({"orig": p, "mapped": id_hits[p], "tier": "same_gene_id_diff", "pident": None, "qcov": None})
                elif p in blast_best:
                    s, pi, qc, bs = blast_best[p]
                    if pi >= 95 and qc >= 80:
                        tier = "A"
                    elif pi >= 85 and qc >= 60:
                        tier = "B"
                    elif pi >= 70 and qc >= 50:
                        tier = "C"
                    else:
                        tier = "D"
                    plist.append({"orig": p, "mapped": s if tier in ("A", "B", "C") else p, "tier": tier, "pident": pi, "qcov": qc})
                else:
                    plist.append({"orig": p, "mapped": p, "tier": "D", "pident": None, "qcov": None})
            tiers[b] = plist
    with open(TIER_CACHE, "w", encoding="utf-8") as fh:
        json.dump({"version": CACHE_VERSION, "tiers": tiers}, fh, ensure_ascii=False)
    print("tier cache saved:", TIER_CACHE)

# ---------- Phase 2: evaluation ----------
def gold_class(classes_str):
    cls = [c.strip() for c in (classes_str or "").split(";") if c.strip()]
    out = set()
    for c in cls:
        cl = c.lower()
        if "terpene" in cl:
            out.add("terpene")
        elif "pks" in cl or "polyketide" in cl:
            out.add("polyketide")
        elif "alkaloid" in cl:
            out.add("alkaloid")
        elif "saccharide" in cl:
            out.add("saccharide")
        elif "fatty" in cl:
            out.add("fatty_acid")
        elif "nrp" in cl:
            out.add("nrp")
    return out or {"other"}

TIER_LBL = {
    "A": "Tier A (same ID/updated ID/≥95%)",
    "B": "Tier B (85-95%)",
    "C": "Tier C (70-85%)",
    "D": "Tier D/no hit",
}

LEVEL_LBL = {
    "leak": ("data leakage (>95%)", "no"),
    "high": ("high homology (80-95%)", "part"),
    "mod": ("moderate homology (70-80%)", "cflag"),
    "low": ("low homology (<70%)", "ok"),
}

def cdhit_cell(b):
    d = cdhit.get(b)
    if not d:
        return '<span class="note">—</span>'
    lbl, cls = LEVEL_LBL[d["level"]]
    s1 = f'S1 {d["s1_max"]:.1f}%' if "s1_max" in d else ""
    s3 = f'S3 {d["s3_max"]:.1f}%' if "s3_max" in d else ""
    both = " / ".join(x for x in (s1, s3) if x)
    cov = d.get("s1_cov", "—")
    return (f'<span class="badge {cls}">{lbl}</span><br>'
            f'<span class="tier">{both}<br>coverage {html.escape(cov)}</span>')

species_results = []
bgc_rows = []
excluded_rows = []

for asm in tested_asm:
    sp = asm2sp[asm]
    clusters, gene2cluster = {}, {}
    with open(os.path.join(ANA, asm, "final_bgc_predictions.csv"), encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            cid = r["Predicted_Cluster_ID"]
            genes = [g.strip() for g in (r.get("gene_ids") or "").split(",") if g.strip()]
            clusters[cid] = {
                "contig": r.get("contig_id", ""), "n_genes": r.get("n_genes", ""),
                "ptype": (r.get("product_type") or "").strip(),
                "pconf": (r.get("product_confidence") or "").strip(),
            }
            for g in genes:
                gene2cluster.setdefault(g, cid)

    bgcs = [b for b in bgc_prot if prod.get(b, {}).get("Species") == sp]
    stage1_ids = load_stage1(asm)
    n_eval = n_hit = 0
    n_recov50 = n_recov80 = n_recov100 = 0
    n_mapped = n_found = 0
    n_s1_mapped = n_s1_found = 0
    n_prod_ok = n_prod_eval = 0
    for b in sorted(bgcs):
        plist = tiers[b]
        comp = prod[b]["Compounds"]
        cls = gold_class(prod[b]["Biosynthetic_Class"])
        gct = Counter(TIER_GROUP[e["tier"]] for e in plist)   # grouped A/B/C/D counts
        nD = gct.get("D", 0)
        mapped_ids = [e["mapped"] for e in plist if TIER_GROUP[e["tier"]] in MAPPED_TIERS]
        s1_found = sum(1 for g in mapped_ids if g in stage1_ids)
        n_s1_mapped += len(mapped_ids)
        n_s1_found += s1_found
        if nD or not mapped_ids:
            dgenes = [e["orig"] for e in plist if TIER_GROUP[e["tier"]] == "D"]
            reason = f"contains {nD} D-tier/no-hit protein(s)" if nD else "no mapped genes"
            found_x = [g for g in mapped_ids if g in gene2cluster]
            cnt_x = Counter(gene2cluster[g] for g in found_x)
            bcov_x = (max(cnt_x.values()) / len(mapped_ids)) if cnt_x else 0.0
            excluded_rows.append({"species": sp, "bgc": b, "comp": comp,
                                  "reason": reason, "d_genes": dgenes, "n_all": len(plist),
                                  "tier_ct": dict(gct), "n_mapped": len(mapped_ids),
                                  "n_found": len(found_x), "best_cov": bcov_x,
                                  "cov": len(found_x) / len(mapped_ids) if mapped_ids else 0,
                                  "s1_found": s1_found,
                                  "hit": bool(found_x), "cls": ",".join(sorted(cls))})
            continue

        n_eval += 1
        n_mapped += len(mapped_ids)
        found = [g for g in mapped_ids if g in gene2cluster]
        n_found += len(found)
        hit = bool(found)
        cnt = Counter(gene2cluster[g] for g in found)
        main_cid = max(cnt, key=cnt.get) if cnt else None
        best_cov = (cnt[main_cid] / len(mapped_ids)) if main_cid else 0.0
        n_hit += hit
        n_recov50 += best_cov >= 0.5
        n_recov80 += best_cov >= 0.8
        n_recov100 += best_cov >= 1.0

        ptxt, p_ok = "—", None
        if hit and main_cid:
            c = clusters[main_cid]
            if c["ptype"]:
                ptxt = f'{c["ptype"]} ({float(c["pconf"]):.2f})' if c["pconf"] else c["ptype"]
                n_prod_eval += 1
                p_ok = c["ptype"] in cls
                n_prod_ok += p_ok

        bgc_rows.append({
            "species": sp, "bgc": b, "comp": comp, "cls": ",".join(sorted(cls)),
            "tier_ct": dict(gct), "n_all": len(plist),
            "n_mapped": len(mapped_ids), "n_found": len(found), "s1_found": s1_found,
            "cov": len(found) / len(mapped_ids),
            "best_cov": best_cov, "hit": hit, "recov": best_cov >= 0.5,
            "main_cid": main_cid or "—", "main_cnt": cnt[main_cid] if main_cid else 0,
            "prod_pred": ptxt, "prod_ok": p_ok,
            "n_pred_clusters": len(clusters),
        })

    species_results.append({
        "species": sp, "asm": asm, "n_gold": len(bgcs), "n_eval": n_eval,
        "n_excl": len(bgcs) - n_eval,
        "n_mapped": n_mapped, "n_found": n_found,
        "gene_cov": n_found / n_mapped if n_mapped else 0,
        "n_s1_mapped": n_s1_mapped, "n_s1_found": n_s1_found,
        "s1_rate": n_s1_found / n_s1_mapped if n_s1_mapped else 0,
        "n_hit": n_hit, "hit_rate": n_hit / n_eval if n_eval else 0,
        "n_recov50": n_recov50, "recov50": n_recov50 / n_eval if n_eval else 0,
        "n_recov80": n_recov80, "recov80": n_recov80 / n_eval if n_eval else 0,
        "n_recov100": n_recov100, "recov100": n_recov100 / n_eval if n_eval else 0,
        "n_prod_ok": n_prod_ok, "n_prod_eval": n_prod_eval,
        "prod_acc": n_prod_ok / n_prod_eval if n_prod_eval else None,
        "n_pred_clusters": len(clusters),
    })

tot_gold = sum(r["n_gold"] for r in species_results)
tot_eval = sum(r["n_eval"] for r in species_results)
tot_excl = sum(r["n_excl"] for r in species_results)
tot_mapped = sum(r["n_mapped"] for r in species_results)
tot_found = sum(r["n_found"] for r in species_results)
tot_hit = sum(r["n_hit"] for r in species_results)
tot_s1m = sum(r["n_s1_mapped"] for r in species_results)
tot_s1f = sum(r["n_s1_found"] for r in species_results)
tot_recov50 = sum(r["n_recov50"] for r in species_results)
tot_recov80 = sum(r["n_recov80"] for r in species_results)
tot_recov100 = sum(r["n_recov100"] for r in species_results)
tot_pok = sum(r["n_prod_ok"] for r in species_results)
tot_pev = sum(r["n_prod_eval"] for r in species_results)

untested = sorted(set(sp2faa) - tested_sp)

# ---------- Phase 3: HTML ----------
def pct(v):
    return f"{v*100:.1f}%"
def bar(v, color="#2f6fd6"):
    w = max(2, min(150, int(v * 150)))
    return f'<svg width="150" height="12"><rect width="150" height="12" fill="#eef1f5" rx="6"/><rect width="{w}" height="12" fill="{color}" rx="6"/></svg>'

parts = ["""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Plant BGC Prediction Coverage Evaluation Report</title>
<style>
body{font-family:"Segoe UI",system-ui,sans-serif;margin:24px;background:#f7f8fa;color:#222}
h1{font-size:22px}h2{font-size:17px;margin-top:28px}
.summary{display:flex;gap:12px;margin:16px 0;flex-wrap:wrap}
.card{background:#fff;border-radius:8px;padding:12px 20px;box-shadow:0 1px 3px rgba(0,0,0,.08);text-align:center}
.card .num{font-size:26px;font-weight:700;color:#1a4d8f}.card .lbl{font-size:12px;color:#666}
.card .num.g{color:#2e9e5b}.card .num.o{color:#e0a51e}.card .num.r{color:#c94f4f}
table{border-collapse:collapse;width:100%;font-size:13px;background:#fff;box-shadow:0 1px 3px rgba(0,0,0,.08)}
th{background:#eef1f5;text-align:left;padding:7px 10px}td{padding:6px 10px;border-top:1px solid #eee}
td.id{font-family:Consolas,monospace}td.num{text-align:center}
tr.alld td, tr.alld td.id{color:#b5b5b5}
tr.alld td .spname::after{content:" (all contain tier D, entire species excluded)";color:#c94f4f;font-size:11px;margin-left:6px}
.badge{display:inline-block;padding:2px 8px;border-radius:10px;font-size:12px;color:#fff;white-space:nowrap}
.ok{background:#2e9e5b}.part{background:#e0a51e}.no{background:#c94f4f}.na{background:#999}.cflag{background:#e08a1e}
details{background:#fff;border-radius:8px;margin:12px 0;box-shadow:0 1px 3px rgba(0,0,0,.08)}
summary{cursor:pointer;padding:12px 16px;font-weight:600;font-size:15px}
summary .cnt{font-weight:400;color:#666;font-size:13px;margin-left:8px}
.note{color:#888;font-size:12px}.tier{font-family:Consolas,monospace;font-size:12px;color:#555}
</style></head><body>
<h1>Plant BGC Prediction Coverage Evaluation Report</h1>
<p class="note"><b>Gene match tier definitions</b> (gold-standard MIBIG protein → current proteome):
<b>Tier A</b> = same ID / identical sequence with updated ID / DIAMOND ≥95% identity (treated as the same gene);
<b>Tier B</b> = 85–95% identity (very strong homology); <b>Tier C</b> = 70–85% identity (homologous); <b>Tier D</b> = no hit, or not recommended to be treated as the same gene.</p>
<p class="note">Evaluation criteria: <b>evaluable BGC = all genes at tier C or above (A/B/C, no tier D/no hit)</b>; any BGC containing a tier D gene is excluded as a whole.
BGC hit rate = proportion of evaluable BGCs in which ≥1 mapped gene falls into any predicted cluster;
Cluster recovery rate = proportion of evaluable BGCs whose best single predicted cluster covers <b>50% / 80% / 100%</b> of the mapped genes.
The "Training-set homology (CD-HIT)" column comes from cd-hit-result (highest LCS similarity of the test BGC vs Stage1/Stage3 training-set proteins),
and is used to flag data leakage and homology strata: >95% data leakage, 80-95% high homology, 70-80% moderate homology, &lt;70% low homology (normal).
Excluded-set BGCs also list the partial detection of their ≥ tier C genes in the predictions, for reference.</p>
<div class="summary">
<div class="card"><div class="num">""" + str(len(species_results)) + """</div><div class="lbl">Test species</div></div>
<div class="card"><div class="num">""" + str(tot_gold) + """</div><div class="lbl">Gold-standard BGCs</div></div>
<div class="card"><div class="num">""" + str(tot_eval) + """</div><div class="lbl">Evaluable BGCs (all genes ≥ tier C)</div></div>
<div class="card"><div class="num r">""" + str(tot_excl) + """</div><div class="lbl">Excluded BGCs (contain tier D)</div></div>
</div>
<div class="summary">
<div class="card"><div class="num">""" + f"{tot_mapped}" + """</div><div class="lbl">Mapped gold-standard genes (tiers A/B/C)</div></div>
<div class="card"><div class="num">""" + pct(tot_found / tot_mapped if tot_mapped else 0) + """</div><div class="lbl">Gene coverage (evaluable set)</div></div>
<div class="card"><div class="num">""" + pct(tot_s1f / tot_s1m if tot_s1m else 0) + f"""</div><div class="lbl">Sequence detection rate (all BGCs · stage1 coarse screen, {tot_s1f}/{tot_s1m})</div></div>
<div class="card"><div class="num g">""" + pct(tot_hit / tot_eval if tot_eval else 0) + f"""</div><div class="lbl">BGC hit rate (≥1 gene, {tot_hit}/{tot_eval})</div></div>
<div class="card"><div class="num g">""" + pct(tot_recov50 / tot_eval if tot_eval else 0) + f"""</div><div class="lbl">Cluster recovery ≥50% ({tot_recov50}/{tot_eval})</div></div>
<div class="card"><div class="num g">""" + pct(tot_recov80 / tot_eval if tot_eval else 0) + f"""</div><div class="lbl">Cluster recovery ≥80% ({tot_recov80}/{tot_eval})</div></div>
<div class="card"><div class="num g">""" + pct(tot_recov100 / tot_eval if tot_eval else 0) + f"""</div><div class="lbl">Cluster recovery 100% ({tot_recov100}/{tot_eval})</div></div>
<div class="card"><div class="num">""" + (pct(tot_pok / tot_pev) if tot_pev else "—") + f"""</div><div class="lbl">Product accuracy ({tot_pok}/{tot_pev})</div></div>
</div>
<h2>Per-species summary</h2>
<table><tr><th>Species</th><th>Assembly</th><th>Predicted clusters</th><th>Gold-standard BGCs</th><th>Evaluable</th><th>Excluded</th><th>Mapped genes</th><th>Gene coverage</th><th>Sequence detection rate (all BGCs · stage1)</th><th>BGC hit</th><th>Cluster recovery ≥50%</th><th>Cluster recovery ≥80%</th><th>Cluster recovery 100%</th><th>Product accuracy</th></tr>"""]

for r in sorted(species_results, key=lambda x: -x["recov50"]):
    pa = pct(r["prod_acc"]) if r["prod_acc"] is not None else "—"
    rowcls = ' class="alld"' if r["n_gold"] > 0 and r["n_eval"] == 0 else ""
    parts.append(f'<tr{rowcls}><td><span class="spname">{html.escape(r["species"])}</span></td><td class="id">{r["asm"]}</td>'
                 f'<td class="num">{r["n_pred_clusters"]}</td>'
                 f'<td class="num">{r["n_gold"]}</td><td class="num">{r["n_eval"]}</td><td class="num">{r["n_excl"]}</td>'
                 f'<td class="num">{r["n_mapped"]}</td>'
                 f'<td class="num">{pct(r["gene_cov"])}</td><td>{bar(r["gene_cov"])}</td>'
                 f'<td class="num">{r["n_s1_found"]}/{r["n_s1_mapped"]} ({pct(r["s1_rate"])})</td>'
                 f'<td class="num">{r["n_hit"]}/{r["n_eval"]} ({pct(r["hit_rate"])})</td>'
                 f'<td class="num">{r["n_recov50"]}/{r["n_eval"]} ({pct(r["recov50"])})</td>'
                 f'<td class="num">{r["n_recov80"]}/{r["n_eval"]} ({pct(r["recov80"])})</td>'
                 f'<td class="num">{r["n_recov100"]}/{r["n_eval"]} ({pct(r["recov100"])})</td>'
                 f'<td class="num">{pa}</td></tr>')

parts.append("</table>")

# CD-HIT leakage stratification statistics (all BGCs covered by this report)
lev_all = Counter()
for d in bgc_rows + excluded_rows:
    dd = cdhit.get(d["bgc"])
    if dd:
        lev_all[dd["level"]] += 1
n_cd = sum(lev_all.values())
if n_cd:
    parts.append(f'<p class="note"><b>CD-HIT training-set homology strata</b> (cd-hit-result/identity.md, {n_cd} BGCs in this report have data): '
                 f'<span class="badge no">data leakage {lev_all.get("leak", 0)}</span> '
                 f'<span class="badge part">high homology {lev_all.get("high", 0)}</span> '
                 f'<span class="badge cflag">moderate homology {lev_all.get("mod", 0)}</span> '
                 f'<span class="badge ok">low homology {lev_all.get("low", 0)}</span> — '
                 f'predictions for data-leakage BGCs (highest similarity to the training set >95%) cannot serve as evidence of generalization ability and are only a consistency check.</p>')

parts.append("<h2>BGC-level details (evaluable set + excluded set)</h2>")
by_sp = {}
for d in bgc_rows:
    d["_excl"] = False
    by_sp.setdefault(d["species"], []).append(d)
for d in excluded_rows:
    d["_excl"] = True
    by_sp.setdefault(d["species"], []).append(d)
for sp in sorted(by_sp, key=lambda s: -len(by_sp[s])):
    ds = by_sp[sp]
    ne = sum(1 for d in ds if not d["_excl"])
    nh = sum(1 for d in ds if d.get("hit"))
    parts.append(f'<details><summary>{html.escape(sp)}<span class="cnt">{len(ds)} BGCs (evaluable {ne} · excluded {len(ds)-ne}) · detected {nh}</span></summary>')
    parts.append('<table><tr><th>BGC</th><th>Product</th><th>Gold-standard class</th><th>Gene tier composition</th><th>Mapped/found genes</th><th>stage1 coarse-screen detection</th><th>Gene coverage</th><th>Best cluster coverage</th><th>Status</th><th>Main predicted cluster</th><th>Product prediction/verdict</th><th>Training-set homology (CD-HIT)</th></tr>')
    for d in sorted(ds, key=lambda x: -x["best_cov"]):
        tc = d["tier_ct"]
        tstr = " · ".join(f"{TIER_LBL[k]} {v}" for k, v in
                         (("A", tc.get("A", 0)), ("B", tc.get("B", 0)), ("C", tc.get("C", 0))) if v)
        if tc.get("D", 0):
            tstr += (f' · <b style="color:#c94f4f">Tier D {tc["D"]}</b>' if tstr else f'<b style="color:#c94f4f">Tier D {tc["D"]}</b>')
        if d["_excl"]:
            st = (f'<span class="badge no">excluded (tier D)</span><br>'
                  f'<span class="note">≥ tier C partial detection {d["n_found"]}/{d["n_mapped"]}</span>')
            cluster = "—"
            prodcell = "—"
        else:
            if d["recov"]:
                st = '<span class="badge ok">cluster recovered (≥50%)</span>'
            elif d["hit"]:
                st = '<span class="badge part">partial hit</span>'
            else:
                st = '<span class="badge no">not detected</span>'
            cluster = f'{d["main_cid"]}<span class="note"> ({d["main_cnt"]} genes)</span>'
            pj = "—" if d["prod_ok"] is None else ('<span class="badge ok">correct</span>' if d["prod_ok"] else '<span class="badge no">incorrect</span>')
            prodcell = f'{html.escape(d["prod_pred"])} {pj}'
        parts.append(f'<tr><td class="id">{d["bgc"]}</td><td>{html.escape(d["comp"][:36])}</td><td>{html.escape(d["cls"])}</td>'
                     f'<td class="tier">{tstr}</td>'
                     f'<td class="num">{d["n_found"]}/{d["n_mapped"]}</td>'
                     f'<td class="num">{d["s1_found"]}/{d["n_mapped"]}</td>'
                     f'<td class="num">{pct(d["cov"])}</td>'
                     f'<td class="num">{pct(d["best_cov"])}</td><td>{st}</td>'
                     f'<td class="id">{cluster}</td>'
                     f'<td>{prodcell}</td><td>{cdhit_cell(d["bgc"])}</td></tr>')
    parts.append("</table></details>")

parts.append("<h2>D-tier gene list of excluded BGCs</h2>")
parts.append('<table><tr><th>Species</th><th>BGC</th><th>Product</th><th>Total genes</th><th>Exclusion reason</th><th>D-tier genes (original ID)</th></tr>')
for d in sorted(excluded_rows, key=lambda x: x["species"]):
    dg = ", ".join(d["d_genes"][:8]) + (f" and {len(d['d_genes'])} more" if len(d["d_genes"]) > 8 else "")
    parts.append(f'<tr><td>{html.escape(d["species"])}</td><td class="id">{d["bgc"]}</td><td>{html.escape(d["comp"][:36])}</td>'
                 f'<td class="num">{d["n_all"]}</td><td>{d["reason"]}</td><td class="tier">{html.escape(dg)}</td></tr>')
parts.append("</table>")

parts.append(f'<p class="note">Untested species: {html.escape(", ".join(untested) or "none")} (no prediction results); S. habrochaites has no proteome data and is not listed. Generated by build_coverage_report.py.</p>')
parts.append("</body></html>")

with open(OUT_HTML, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts))

print("HTML:", OUT_HTML)
print(f"gold={tot_gold} evaluable={tot_eval} excluded={tot_excl}")
print(f"gene_cov={pct(tot_found/tot_mapped if tot_mapped else 0)} s1={tot_s1f}/{tot_s1m}={pct(tot_s1f/tot_s1m if tot_s1m else 0)} "
      f"hit={tot_hit}/{tot_eval}={pct(tot_hit/tot_eval if tot_eval else 0)} "
      f"recov50={tot_recov50} recov80={tot_recov80} recov100={tot_recov100} prod={pct(tot_pok/tot_pev) if tot_pev else '-'}")
for r in species_results:
    pa = f'{r["prod_acc"]*100:.0f}%' if r["prod_acc"] is not None else "-"
    print(f'{r["species"]:32s} gold={r["n_gold"]:2d} eval={r["n_eval"]:2d} excl={r["n_excl"]:2d} '
          f'gene={pct(r["gene_cov"])} hit={r["n_hit"]}/{r["n_eval"]} '
          f'r50={r["n_recov50"]} r80={r["n_recov80"]} r100={r["n_recov100"]} prod={pa}')
