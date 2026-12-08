# -*- coding: utf-8 -*-
"""coverage_report_v2: for each BGC, choose as the evaluation coordinate system the assembly with the most mapped genes,
including the analysis results of the 5 newly added assemblies (GCA_000151685.2/GCA_000510995.2/GCA_001433935.1/GCF_000188115.4/GCF_001659605.2).
Exclusion rules are the same as v1: a BGC is evaluable only if all genes are at tier C or above and mapped within the same assembly.
Data source: protein_match_all.json (written by build_integrated_report.py)
"""
import os
import csv
import json
import re
import html
from collections import Counter, defaultdict

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
OUT = os.path.join(BASE, "coverage_report_v2.html")
ANA = os.path.join(BASE, "analyzeresults")
TESTED = {d for d in os.listdir(ANA) if os.path.isdir(os.path.join(ANA, d))}
# Assemblies used by v1 protein_tiers = those in analyzeresults but not among the 5 newly added ones
prod = {r["BGC_ID"]: r for r in csv.DictReader(open(os.path.join(BASE, "plant_BGC_info.csv"), encoding="utf-8-sig", newline=""))}
match_all = json.load(open(os.path.join(BASE, "protein_match_all.json"), encoding="utf-8"))
tj = json.load(open(os.path.join(BASE, "protein_tiers.json"), encoding="utf-8"))["tiers"]
map_rows = list(csv.DictReader(open(os.path.join(BASE, "faa_files", "faa_species_map.csv"), encoding="utf-8-sig", newline="")))
NEW5 = {"GCA_000151685.2", "GCA_000510995.2", "GCA_001433935.1", "GCF_000188115.4", "GCF_001659605.2"}
sp2asm = {}
for r in map_rows:
    sp2asm.setdefault(r["species"], []).append(r["assembly_acc"])
sp2v1asm = {r["species"]: r["assembly_acc"] for r in map_rows
            if r["assembly_acc"] in TESTED and r["assembly_acc"] not in NEW5}

TIER_GROUP = {"same_id": "A", "same_gene_id_diff": "A", "A": "A", "B": "B", "C": "C", "D": "D"}
MAPPED = {"A", "B", "C"}

def parse_asm(note):
    m = re.search(r"来源组装 (\S+)", note or "")
    return m.group(1) if m else None

# ---------- Assembly-level prediction data cache ----------
_cache = {}

def load_stage1(asm):
    if asm not in _cache:
        p = os.path.join(ANA, asm, "stage1", "predicted_bgc_genes.fasta")
        ids = set()
        if os.path.exists(p):
            for line in open(p, encoding="utf-8", errors="replace"):
                if line.startswith(">"):
                    ids.add(line[1:].split()[0])
        _cache[asm] = ids
    return _cache[asm]

def load_final(asm):
    if ("final", asm) not in _cache:
        p = os.path.join(ANA, asm, "final_bgc_predictions.csv")
        clusters, g2c = [], {}
        if os.path.exists(p):
            for r in csv.DictReader(open(p, encoding="utf-8-sig", newline="")):
                gids = [g for g in r["gene_ids"].split(",") if g]
                clusters.append({"cid": r["Predicted_Cluster_ID"], "genes": set(gids), "product": r["product_type"]})
                for g in gids:
                    g2c[g] = r["Predicted_Cluster_ID"]
        _cache[("final", asm)] = (clusters, g2c)
    return _cache[("final", asm)]

# ---------- CD-HIT ----------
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
                cov = parts[4]
            except (IndexError, ValueError):
                continue
            d = out.setdefault(bgc, {})
            d[f"{sec}_max"] = mx
            d[f"{sec}_cov"] = cov
    for d in out.values():
        mx = max(d.get("s1_max", 0), d.get("s3_max", 0))
        d["level"] = "leak" if mx > 95 else ("high" if mx >= 80 else ("mod" if mx >= 70 else "low"))
    return out

cdhit = parse_cdhit() if os.path.exists(CDHIT_MD) else {}
LEVEL_LBL = {"leak": ("data leakage (>95%)", "no"), "high": ("high homology (80-95%)", "part"),
             "mod": ("moderate homology (70-80%)", "cflag"), "low": ("low homology (<70%)", "ok")}

def cdhit_cell(b):
    d = cdhit.get(b)
    if not d:
        return '<span class="note">—</span>'
    lbl, cls = LEVEL_LBL[d["level"]]
    s1 = f'S1 {d["s1_max"]:.1f}%' if "s1_max" in d else ""
    s3 = f'S3 {d["s3_max"]:.1f}%' if "s3_max" in d else ""
    both = " / ".join(x for x in (s1, s3) if x)
    return (f'<span class="badge {cls}">{lbl}</span><br>'
            f'<span class="tier">{both}<br>coverage {html.escape(d.get("s1_cov", "—"))}</span>')

# ---------- Evaluation ----------
bgc_rows, excluded_rows, species_results = [], [], []

for sp in sorted(match_all):
    s_m = s_f = s1_m = s1_f = 0
    n_eval = n_hit = n_r50 = n_r80 = n_r100 = n_pok = n_pev = 0
    for bgc, comp, plist in match_all[sp]:
        if bgc not in prod:
            continue
        n_all = len(plist)
        cls = set(x.strip() for x in prod[bgc]["Biosynthetic_Class"].replace(";", ",").split(",") if x.strip())

        # ---- Merge candidate coordinate systems: v1 protein_tiers (single test assembly) + match_all (best across assemblies) ----
        # cand[asm][orig] = {"gold": gold-standard ID in that assembly's namespace, "status": tier}
        cand = defaultdict(dict)
        v1_asm = sp2v1asm.get(sp)
        for e in tj.get(bgc, []):
            tg = TIER_GROUP.get(e["tier"], "D")
            if tg in MAPPED and v1_asm:
                cand[v1_asm][e["orig"]] = {"gold": e["mapped"], "status": e["tier"]}
        for p, f, st, _pi, _qc, note in plist:
            if TIER_GROUP.get(st) in MAPPED:
                a = parse_asm(note)
                if a:
                    cand[a][p] = {"gold": f, "status": st}
        d_genes = [p for p, _f, st, _pi, _qc, _n in plist if st == "D"]
        d_genes += [e["orig"] for e in tj.get(bgc, []) if TIER_GROUP.get(e["tier"]) == "D"]
        d_genes = [p for p in d_genes if not any(p in s for s in cand.values())]

        def partial_eval(asm, mdict):
            _s1 = load_stage1(asm)
            _clusters, _g2c = load_final(asm)
            golds = [mdict[p]["gold"] for p in mdict]
            _found = [g for g in golds if g in _g2c]
            _cnt = Counter(_g2c[g] for g in _found)
            _bcov = (max(_cnt.values()) / len(golds)) if _cnt else 0.0
            _s1f = sum(1 for g in golds if g in _s1)
            return _found, _bcov, _s1f, len(golds), _clusters, _g2c

        if not cand:
            excluded_rows.append({"species": sp, "bgc": bgc, "comp": comp, "asm": "—",
                                  "reason": "no mapped genes (no assembly with available analysis results)",
                                  "n_all": n_all, "tier_ct": Counter(), "d_genes": d_genes,
                                  "n_mapped": 0, "n_found": 0, "best_cov": 0.0, "cov": 0.0,
                                  "s1_found": 0, "hit": False, "cls": prod[bgc]["Biosynthetic_Class"]})
            continue
        # Selection: prefer an assembly covering all genes (evaluable), otherwise the one with the most mapped genes; on ties prefer the v1 assembly
        complete = [a for a, s in cand.items() if len(s) == n_all]
        if complete:
            best_asm = v1_asm if v1_asm in complete else min(complete, key=lambda a: (a not in TESTED, a))
        else:
            best_asm = min(cand, key=lambda a: (-len(cand[a]), a not in TESTED, a))
        mdict = cand[best_asm]
        if len(mdict) < n_all:
            n_d = n_all - len(mdict)
            reason = (f"contains {len(d_genes)} D-tier protein(s)" if d_genes
                      else f"split across assemblies: {best_asm} covers only {len(mdict)}/{n_all} genes")
            found, bcov, s1f, n_m, _c, _g = partial_eval(best_asm, mdict)
            s1_m += n_m
            s1_f += s1f
            st_of = {p: next(cand[a][p]["status"] for a in cand if p in cand[a]) for p in mdict}
            tier_ct = Counter([TIER_GROUP.get(st_of[p], "A") for p in mdict] + ["D"] * len(d_genes))
            excluded_rows.append({"species": sp, "bgc": bgc, "comp": comp, "asm": best_asm,
                                  "reason": reason, "n_all": n_all, "tier_ct": tier_ct, "d_genes": d_genes,
                                  "n_mapped": len(mdict), "n_found": len(found), "best_cov": bcov,
                                  "cov": len(found) / len(mdict) if mdict else 0,
                                  "s1_found": s1f, "hit": bool(found), "cls": prod[bgc]["Biosynthetic_Class"]})
            continue

        # ---- Evaluable: all genes ≥C and mapped within the same assembly ----
        gold = [mdict[p]["gold"] for p in mdict]
        s1 = load_stage1(best_asm)
        _clusters, g2c = load_final(best_asm)
        s1f = sum(1 for g in gold if g in s1)
        s1_m += len(gold)
        s1_f += s1f
        found = [p for p in gold if p in g2c]
        cnt = Counter(g2c[g] for g in found)
        cov = len(found) / len(gold)
        bcov = (max(cnt.values()) / len(gold)) if cnt else 0.0
        recov50 = bcov >= 0.5
        recov80 = bcov >= 0.8
        recov100 = bcov >= 0.999999
        hit = bool(found)
        prod_pred, prod_ok = "—", None
        main = "—"
        if cnt:
            main = max(cnt, key=lambda c: (cnt[c], c))
            row = next((c for c in _clusters if c["cid"] == main), None)
            if row:
                prod_pred = row["product"]
                prod_ok = prod_pred.lower() in {c.lower() for c in cls}
                n_pev += 1
                n_pok += 1 if prod_ok else 0
        s_m += len(gold)
        s_f += len(found)
        n_eval += 1
        n_hit += hit
        n_r50 += recov50
        n_r80 += recov80
        n_r100 += recov100
        st_of = {p: next(cand[a][p]["status"] for a in cand if p in cand[a]) for p in mdict}
        tier_ct = Counter(TIER_GROUP.get(st_of[p], "A") for p in mdict)
        bgc_rows.append({"species": sp, "bgc": bgc, "comp": comp, "asm": best_asm, "cls": prod[bgc]["Biosynthetic_Class"],
                         "tier_ct": tier_ct, "n_all": n_all, "n_mapped": len(gold), "n_found": len(found),
                         "s1_found": s1f, "cov": cov, "best_cov": bcov, "hit": hit,
                         "recov": recov50, "recov80": recov80, "recov100": recov100,
                         "main_cid": main, "main_cnt": max(cnt.values()) if cnt else 0,
                         "prod_pred": prod_pred, "prod_ok": prod_ok})
    species_results.append({"species": sp, "n_gold": sum(1 for b, _c, _p in match_all[sp] if b in prod),
                            "n_eval": n_eval, "n_excl": sum(1 for b, _c, _p in match_all[sp] if b in prod) - n_eval,
                            "n_mapped": s_m, "n_found": s_f, "gene_cov": s_f / s_m if s_m else 0,
                            "n_s1_mapped": s1_m, "n_s1_found": s1_f, "s1_rate": s1_f / s1_m if s1_m else 0,
                            "n_hit": n_hit, "hit_rate": n_hit / n_eval if n_eval else 0,
                            "n_r50": n_r50, "n_r80": n_r80, "n_r100": n_r100,
                            "n_prod_ok": n_pok, "n_prod_ev": n_pev,
                            "asms": sorted({d["asm"] for d in bgc_rows + excluded_rows
                                            if d["species"] == sp and d["asm"] != "—"})})

# ---------- Summary ----------
def pct(x):
    return f"{x*100:.1f}%"

tot_eval = sum(r["n_eval"] for r in species_results)
tot_gold = sum(r["n_gold"] for r in species_results)
tot_mapped = sum(r["n_mapped"] for r in species_results)
tot_found = sum(r["n_found"] for r in species_results)
tot_s1m = sum(r["n_s1_mapped"] for r in species_results)
tot_s1f = sum(r["n_s1_found"] for r in species_results)
tot_hit = sum(r["n_hit"] for r in species_results)
tot_r50 = sum(r["n_r50"] for r in species_results)
tot_r80 = sum(r["n_r80"] for r in species_results)
tot_r100 = sum(r["n_r100"] for r in species_results)
tot_pok = sum(r["n_prod_ok"] for r in species_results)
tot_pev = sum(r["n_prod_ev"] for r in species_results)

V1 = {"eval": 20, "gold": 32, "hit": 18, "r50": 15, "r80": 9, "r100": 8,
      "gene_cov": 61.7, "s1": "158/240 (65.8%)", "prod": "14/18"}

def bar(v):
    w = int(v * 100)
    return (f'<div style="background:#e8ecf3;border-radius:3px;height:12px;width:90px;display:inline-block;'
            f'vertical-align:middle"><div style="background:#3b7dd8;height:12px;width:{w}%;border-radius:3px"></div></div>')

# ---------- HTML ----------
parts = ["""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Plant BGC Prediction Coverage Evaluation Report v2</title><style>
body{font-family:"Segoe UI",system-ui,sans-serif;margin:24px;background:#f7f9fc;color:#2c3e50}
h1{font-size:22px}h2{font-size:17px;margin-top:28px;border-left:4px solid #3b7dd8;padding-left:8px}
.cards{display:flex;flex-wrap:wrap;gap:12px;margin:14px 0}
.card{background:#fff;border:1px solid #e3e8ef;border-radius:8px;padding:10px 16px;min-width:150px;box-shadow:0 1px 3px rgba(0,0,0,.04)}
.card .num{font-size:22px;font-weight:700;color:#3b7dd8}.card .num.g{color:#2e9e5b}
.card .lbl{font-size:12px;color:#7b8794;margin-top:2px}
table{border-collapse:collapse;width:100%;background:#fff;font-size:13px;margin:8px 0}
th{background:#eef2f7;text-align:left;padding:6px 8px;border:1px solid #dde4ec}
td{padding:5px 8px;border:1px solid #edf1f6;vertical-align:top}
tr.excl td{color:#b3b9c2}
.badge{display:inline-block;padding:1px 7px;border-radius:9px;font-size:11px;color:#fff;margin:1px 2px}
.badge.ok{background:#2e9e5b}.badge.part{background:#e69b3c}.badge.no{background:#c94f4f}.badge.cflag{background:#d4b13c}
.note{color:#8a93a0;font-size:12px}
.tier{font-size:12px}.id{font-family:Consolas,monospace;font-size:12px}
details{margin:6px 0;background:#fff;border:1px solid #e3e8ef;border-radius:6px;padding:6px 10px}
summary{cursor:pointer;font-weight:600}.cnt{font-weight:400;color:#7b8794;font-size:12px;margin-left:8px}
.spname{font-weight:600}
</style></head><body>"""]
parts.append("<h1>Plant BGC Prediction Coverage Evaluation Report v2 (multi-assembly coordinate system)</h1>")
parts.append(f"""<p class="note">Differences from v1: in v1 each species uses only one test assembly as the evaluation coordinate system,
while v2 selects for each BGC the <b>assembly with the most mapped genes</b> as the coordinate system (including the analysis results of the newly added Ricinus JCVI_RCG_1.1, Spinach-1.0.3, Oryza IRGSP-1.0, Tomato SL3.0 and Manihot v8),
so that BGCs previously not evaluable due to proteome version mismatch can now be included.
Exclusion rules are the same as v1: a BGC is evaluable only if <b>all genes are at tier C or above and mapped within the same assembly</b>;
any BGC containing a tier D gene or with mappings split across assemblies is excluded as a whole (but its partial detection is listed for reference).
For BGCs evaluated under a given evaluation assembly coordinate system, the data are the analysis results of that assembly.</p>""")

parts.append("<div class=\"cards\">" +
             f'<div class="card"><div class="num">{tot_eval}/{tot_gold}</div><div class="lbl">Evaluable BGCs / total gold standard</div></div>' +
             f'<div class="card"><div class="num">{pct(tot_found / tot_mapped if tot_mapped else 0)}</div><div class="lbl">Gene coverage (evaluable set)</div></div>' +
             f'<div class="card"><div class="num">{pct(tot_s1f / tot_s1m if tot_s1m else 0)}</div><div class="lbl">Sequence detection rate (all BGCs · stage1 coarse screen, {tot_s1f}/{tot_s1m})</div></div>' +
             f'<div class="card"><div class="num g">{pct(tot_hit / tot_eval if tot_eval else 0)}</div><div class="lbl">BGC hit rate (≥1 gene, {tot_hit}/{tot_eval})</div></div>' +
             f'<div class="card"><div class="num g">{pct(tot_r50 / tot_eval if tot_eval else 0)}</div><div class="lbl">Cluster recovery ≥50% ({tot_r50}/{tot_eval})</div></div>' +
             f'<div class="card"><div class="num g">{pct(tot_r80 / tot_eval if tot_eval else 0)}</div><div class="lbl">Cluster recovery ≥80% ({tot_r80}/{tot_eval})</div></div>' +
             f'<div class="card"><div class="num g">{pct(tot_r100 / tot_eval if tot_eval else 0)}</div><div class="lbl">Cluster recovery 100% ({tot_r100}/{tot_eval})</div></div>' +
             f'<div class="card"><div class="num">{tot_pok}/{tot_pev}</div><div class="lbl">Product accuracy</div></div></div>')

# v1 vs v2 comparison table
v2_vals = {"eval": tot_eval, "gold": tot_gold, "hit": tot_hit,
           "r50": f"{tot_r50}/{tot_eval}", "r80": f"{tot_r80}/{tot_eval}", "r100": f"{tot_r100}/{tot_eval}",
           "gene_cov": f"{pct(tot_found / tot_mapped if tot_mapped else 0)}",
           "s1": f"{tot_s1f}/{tot_s1m} ({pct(tot_s1f / tot_s1m if tot_s1m else 0)})",
           "prod": f"{tot_pok}/{tot_pev}"}
v1_vals = {"eval": "20/32", "gold": 32, "hit": "18/20", "r50": "15/20", "r80": "9/20", "r100": "8/20",
           "gene_cov": "61.7%", "s1": V1["s1"], "prod": V1["prod"]}
rows_cmp = [("Total gold-standard BGCs", "gold"), ("Evaluable BGCs", "eval"), ("Gene coverage (evaluable set)", "gene_cov"),
            ("Sequence detection rate (all BGCs · stage1)", "s1"), ("BGC hit rate (≥1 gene)", "hit"),
            ("Cluster recovery ≥50%", "r50"), ("Cluster recovery ≥80%", "r80"), ("Cluster recovery 100%", "r100"), ("Product accuracy", "prod")]
parts.append("<h2>v1 vs v2 overview comparison</h2><table><tr><th>Metric</th><th>v1 (14 test assemblies)</th><th>v2 (19 test assemblies · multi-coordinate system)</th></tr>")
for lbl, k in rows_cmp:
    parts.append(f'<tr><td>{lbl}</td><td>{v1_vals[k]}</td><td><b>{v2_vals[k]}</b></td></tr>')
parts.append("</table>")

# Per-species summary
parts.append("<h2>Per-species summary</h2>")
parts.append('<table><tr><th>Species</th><th>Evaluation assembly</th><th>Gold-standard BGCs</th><th>Evaluable</th><th>Excluded</th><th>Mapped genes</th><th>Gene coverage</th><th>Sequence detection rate (all BGCs · stage1)</th><th>BGC hit</th><th>Cluster recovery ≥50%</th><th>Cluster recovery ≥80%</th><th>Cluster recovery 100%</th><th>Product accuracy</th></tr>')
for r in sorted(species_results, key=lambda x: -x["n_eval"]):
    all_excl = r["n_eval"] == 0 and r["n_gold"] > 0
    cls_attr = ' class="excl"' if all_excl else ""
    tag = ' <span class="badge no" style="font-size:10px">all excluded</span>' if all_excl else ""
    asms = ", ".join(r["asms"]) if r["asms"] else "—"
    parts.append(f'<tr{cls_attr}><td><span class="spname">{html.escape(r["species"])}</span>{tag}</td>'
                 f'<td class="id">{html.escape(asms)}</td>'
                 f'<td class="num">{r["n_gold"]}</td>'
                 f'<td class="num">{r["n_eval"]}</td><td class="num">{r["n_excl"]}</td>'
                 f'<td class="num">{r["n_mapped"]}</td>'
                 f'<td class="num">{pct(r["gene_cov"])}</td><td>{bar(r["gene_cov"])}</td>'
                 f'<td class="num">{r["n_s1_found"]}/{r["n_s1_mapped"]} ({pct(r["s1_rate"])})</td>'
                 f'<td class="num">{r["n_hit"]}/{r["n_eval"]} ({pct(r["hit_rate"])})</td>'
                 f'<td class="num">{r["n_r50"]}/{r["n_eval"]}</td>'
                 f'<td class="num">{r["n_r80"]}/{r["n_eval"]}</td>'
                 f'<td class="num">{r["n_r100"]}/{r["n_eval"]}</td>'
                 f'<td class="num">{r["n_prod_ok"]}/{r["n_prod_ev"]}</td></tr>')
parts.append("</table>")

# CD-HIT leakage stratification
lev_all = Counter()
for d in bgc_rows + excluded_rows:
    dd = cdhit.get(d["bgc"])
    if dd:
        lev_all[dd["level"]] += 1
n_cd = sum(lev_all.values())
if n_cd:
    parts.append(f'<p class="note"><b>CD-HIT training-set homology strata</b> ({n_cd} BGCs in this report have data): '
                 f'<span class="badge no">data leakage {lev_all.get("leak", 0)}</span> '
                 f'<span class="badge part">high homology {lev_all.get("high", 0)}</span> '
                 f'<span class="badge cflag">moderate homology {lev_all.get("mod", 0)}</span> '
                 f'<span class="badge ok">low homology {lev_all.get("low", 0)}</span> — '
                 f'predictions for data-leakage BGCs cannot serve as evidence of generalization ability.</p>')

# BGC details
parts.append("<h2>BGC-level details (evaluable set + excluded set)</h2>")
by_sp = defaultdict(list)
for d in bgc_rows:
    d["_excl"] = False
    by_sp[d["species"]].append(d)
for d in excluded_rows:
    d["_excl"] = True
    by_sp[d["species"]].append(d)
for sp in sorted(by_sp, key=lambda s: -len(by_sp[s])):
    ds = by_sp[sp]
    ne = sum(1 for d in ds if not d["_excl"])
    nh = sum(1 for d in ds if d.get("hit"))
    parts.append(f'<details><summary>{html.escape(sp)}<span class="cnt">{len(ds)} BGCs (evaluable {ne} · excluded {len(ds)-ne}) · detected {nh}</span></summary>')
    parts.append('<table><tr><th>BGC</th><th>Evaluation assembly</th><th>Product</th><th>Class</th><th>Gene tier composition</th><th>Mapped/found genes</th><th>stage1 coarse-screen detection</th><th>Gene coverage</th><th>Best cluster coverage</th><th>Status</th><th>Main predicted cluster</th><th>Product prediction/verdict</th><th>Training-set homology (CD-HIT)</th></tr>')
    for d in sorted(ds, key=lambda x: -x["best_cov"]):
        tc = d["tier_ct"]
        tstr = " · ".join(f"Tier {k} {tc[k]}" for k in ("A", "B", "C") if tc.get(k))
        if tc.get("D", 0):
            tstr += (f' · <b style="color:#c94f4f">Tier D {tc["D"]}</b>' if tstr else f'<b style="color:#c94f4f">Tier D {tc["D"]}</b>')
        if d["_excl"]:
            st = (f'<span class="badge no">excluded</span><br>'
                  f'<span class="note">≥ tier C partial detection {d["n_found"]}/{d["n_mapped"]}</span>')
            cluster, prodcell = "—", "—"
        else:
            st = ('<span class="badge ok">cluster recovered (≥50%)</span>' if d["recov"]
                  else '<span class="badge part">partial hit</span>' if d["hit"]
                  else '<span class="badge no">not detected</span>')
            cluster = f'{d["main_cid"]}<span class="note"> ({d["main_cnt"]} genes)</span>'
            pj = "—" if d["prod_ok"] is None else ('<span class="badge ok">correct</span>' if d["prod_ok"] else '<span class="badge no">incorrect</span>')
            prodcell = f'{html.escape(d["prod_pred"])} {pj}'
        parts.append(f'<tr><td class="id">{d["bgc"]}</td><td class="id">{d["asm"]}</td>'
                     f'<td>{html.escape(d["comp"][:36])}</td><td>{html.escape(d["cls"])}</td>'
                     f'<td class="tier">{tstr}</td>'
                     f'<td class="num">{d["n_found"]}/{d["n_mapped"]}</td>'
                     f'<td class="num">{d["s1_found"]}/{d["n_mapped"]}</td>'
                     f'<td class="num">{pct(d["cov"])}</td>'
                     f'<td class="num">{pct(d["best_cov"])}</td><td>{st}</td>'
                     f'<td class="id">{cluster}</td><td>{prodcell}</td><td>{cdhit_cell(d["bgc"])}</td></tr>')
    parts.append("</table></details>")

# Excluded set
parts.append("<h2>Details of excluded BGCs</h2>")
parts.append('<table><tr><th>Species</th><th>BGC</th><th>Evaluation assembly (candidate)</th><th>Product</th><th>Total genes</th><th>Exclusion reason</th><th>≥ tier C partial detection</th><th>D-tier genes (original ID)</th></tr>')
for d in sorted(excluded_rows, key=lambda x: x["species"]):
    dg = ", ".join(d["d_genes"][:8]) + (f" and {len(d['d_genes'])} more" if len(d["d_genes"]) > 8 else "")
    parts.append(f'<tr><td>{html.escape(d["species"])}</td><td class="id">{d["bgc"]}</td><td class="id">{d["asm"]}</td>'
                 f'<td>{html.escape(d["comp"][:36])}</td><td class="num">{d["n_all"]}</td><td>{d["reason"]}</td>'
                 f'<td class="num">{d["n_found"]}/{d["n_mapped"]} (stage1 {d["s1_found"]}/{d["n_mapped"]})</td>'
                 f'<td class="tier">{html.escape(dg)}</td></tr>')
parts.append("</table>")

parts.append("</body></html>")
with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts))
print("HTML:", OUT)
print(f"eval={tot_eval}/{tot_gold} gene_cov={pct(tot_found/tot_mapped if tot_mapped else 0)} "
      f"s1={tot_s1f}/{tot_s1m}={pct(tot_s1f/tot_s1m if tot_s1m else 0)} "
      f"hit={tot_hit}/{tot_eval}={pct(tot_hit/tot_eval if tot_eval else 0)} "
      f"r50={tot_r50} r80={tot_r80} r100={tot_r100} prod={tot_pok}/{tot_pev}")
