# -*- coding: utf-8 -*-
"""
Evaluate prediction results vs the MIBIG gold standard
Inputs:
  analyzeresults/<assembly>/final_bgc_predictions.csv   predicted clusters
  analyzeresults/<assembly>/stage3/product_predictions.csv  product class predictions
  species_reference_json/*.json  gold-standard matched_np_ids (already mapped to the current proteome)
  plant_BGC_info.csv             products/classes
  faa_files/faa_species_map.csv  assembly <-> species
Output: eval_report.html
Metrics:
  Gene coverage    : fraction of mapped gold-standard genes present in any predicted cluster
  BGC hit          : >=1 mapped gene falls into a predicted cluster
  Cluster recovery : >=50% of mapped genes fall into the same predicted cluster
  Product accuracy : among hit BGCs, the product class of the main cluster matches the MIBIG class
"""
import os
import csv
import json
import html
from collections import defaultdict

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
ANA = os.path.join(BASE, "analyzeresults")
JSON_DIR = os.path.join(BASE, "species_reference_json")
CSV_PATH = os.path.join(BASE, "plant_BGC_info.csv")
MAP_CSV = os.path.join(FAA_DIR_MAP := os.path.join(BASE, "faa_files"), "faa_species_map.csv")
OUT_HTML = os.path.join(BASE, "eval_report.html")

def safe_name(n):
    return n.replace(".", "").replace(" ", "_")

# assembly -> species
asm2sp, sp2asm = {}, {}
for r in csv.DictReader(open(MAP_CSV, encoding="utf-8-sig", newline="")):
    asm2sp[r["assembly_acc"]] = r["species"]
    sp2asm[r["species"]] = r["assembly_acc"]

prod = {r["BGC_ID"]: r for r in csv.DictReader(open(CSV_PATH, encoding="utf-8-sig", newline=""))}

def gold_class(classes_str):
    """MIBIG class -> model product label"""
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
        elif "saccharide" in cl or "oligosaccharide" in cl or "polysaccharide" in cl:
            out.add("saccharide")
        elif "fatty" in cl:
            out.add("fatty_acid")
        elif "nrp" in cl:
            out.add("nrp")
    return out or {"other"}

results = []          # per species
bgc_details = []      # per bgc
tested, missing = [], []

for asm_dir in sorted(os.listdir(ANA)):
    asm_path = os.path.join(ANA, asm_dir)
    fpath = os.path.join(asm_path, "final_bgc_predictions.csv")
    if not os.path.exists(fpath):
        continue
    sp = asm2sp.get(asm_dir)
    if not sp:
        continue
    tested.append(sp)

    jpath = os.path.join(JSON_DIR, safe_name(sp) + ".json")
    if not os.path.exists(jpath):
        continue
    gold_entries = json.load(open(jpath, encoding="utf-8"))
    # BGCs of this species that are active in the CSV
    gold = [e for e in gold_entries if e["bgc_id"] in prod]

    # Predictions: gene -> cluster
    gene2cluster = {}
    clusters = {}
    for r in csv.DictReader(open(fpath, encoding="utf-8-sig", newline="")):
        cid = r["Predicted_Cluster_ID"]
        clusters[cid] = r
        for g in r["gene_ids"].split(","):
            gene2cluster.setdefault(g.strip(), cid)

    # Product predictions: cluster -> (label, conf)
    ppath = os.path.join(asm_path, "stage3", "product_predictions.csv")
    meta_path = os.path.join(asm_path, "stage3", "product_inference_input", "metadata.csv")
    sample2cluster = {}
    if os.path.exists(meta_path):
        for r in csv.DictReader(open(meta_path, encoding="utf-8-sig", newline="")):
            sample2cluster[r["sample_id"]] = r["cluster_id"]
    prod_pred = {}
    if os.path.exists(ppath) and sample2cluster:
        for r in csv.DictReader(open(ppath, encoding="utf-8-sig", newline="")):
            cid = sample2cluster.get(r["sample_id"])
            if cid:
                prod_pred[cid] = (r["prediction"], float(r["confidence"]))

    n_bgcs = len(gold)
    n_mapped = n_found = 0
    n_hit = n_recov = n_prod_ok = n_prod_eval = 0
    for e in gold:
        b = e["bgc_id"]
        genes = e.get("matched_np_ids", [])
        cls = gold_class(prod[b].get("Biosynthetic_Class", prod[b].get("Classes", "")))
        comp = prod[b].get("Compounds", "")
        found = [(g, gene2cluster[g]) for g in genes if g in gene2cluster]
        n_mapped += len(genes)
        n_found += len(found)
        hit = bool(found)
        # main cluster
        cnt = defaultdict(int)
        for _, cid in found:
            cnt[cid] += 1
        main_cid = max(cnt, key=cnt.get) if cnt else None
        recov = bool(found) and len(found) / len(genes) >= 0.5
        n_hit += hit
        n_recov += recov
        # product
        p_ok = None
        if hit and main_cid and main_cid in prod_pred:
            label, conf = prod_pred[main_cid]
            n_prod_eval += 1
            p_ok = label in cls
            n_prod_ok += p_ok
            ptxt = f'{label} ({conf:.2f})'
        else:
            ptxt = "—"
        bgc_details.append({
            "species": sp, "bgc": b, "comp": comp, "cls": ",".join(sorted(cls)),
            "n_genes": len(genes), "n_found": len(found),
            "recall": len(found) / len(genes) if genes else 0,
            "hit": hit, "recov": recov, "cluster": main_cid or "—",
            "prod_pred": ptxt, "prod_ok": p_ok,
        })
    results.append({
        "species": sp, "asm": asm_dir, "n_bgcs": n_bgcs,
        "n_mapped": n_mapped, "n_found": n_found,
        "gene_recall": n_found / n_mapped if n_mapped else 0,
        "n_hit": n_hit, "n_recov": n_recov,
        "hit_rate": n_hit / n_bgcs if n_bgcs else 0,
        "recov_rate": n_recov / n_bgcs if n_bgcs else 0,
        "n_prod_ok": n_prod_ok, "n_prod_eval": n_prod_eval,
        "prod_acc": n_prod_ok / n_prod_eval if n_prod_eval else None,
    })

# summary
tot_bgcs = sum(r["n_bgcs"] for r in results)
tot_mapped = sum(r["n_mapped"] for r in results)
tot_found = sum(r["n_found"] for r in results)
tot_hit = sum(r["n_hit"] for r in results)
tot_recov = sum(r["n_recov"] for r in results)
tot_pok = sum(r["n_prod_ok"] for r in results)
tot_pev = sum(r["n_prod_eval"] for r in results)

for sp in sorted(sp2asm):
    if sp not in tested:
        missing.append(sp)

def pct(v):
    return f"{v*100:.1f}%"

def bar(v, color="#2f6fd6"):
    w = max(2, int(v * 140))
    return f'<svg width="150" height="12"><rect width="150" height="12" fill="#eef1f5" rx="6"/><rect width="{w}" height="12" fill="{color}" rx="6"/></svg>'

parts = [f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Plant BGC prediction evaluation report</title>
<style>
body{{font-family:"Segoe UI",system-ui,sans-serif;margin:24px;background:#f7f8fa;color:#222}}
h1{{font-size:22px}}h2{{font-size:17px;margin-top:28px}}
.summary{{display:flex;gap:12px;margin:16px 0;flex-wrap:wrap}}
.card{{background:#fff;border-radius:8px;padding:12px 20px;box-shadow:0 1px 3px rgba(0,0,0,.08);text-align:center}}
.card .num{{font-size:26px;font-weight:700;color:#1a4d8f}}.card .lbl{{font-size:12px;color:#666}}
table{{border-collapse:collapse;width:100%;font-size:13px;background:#fff;box-shadow:0 1px 3px rgba(0,0,0,.08)}}
th{{background:#eef1f5;text-align:left;padding:7px 10px}}td{{padding:6px 10px;border-top:1px solid #eee}}
td.id{{font-family:Consolas,monospace}}td.num{{text-align:center}}
.badge{{display:inline-block;padding:2px 8px;border-radius:10px;font-size:12px;color:#fff}}
.ok{{background:#2e9e5b}}.part{{background:#e0a51e}}.no{{background:#c94f4f}}.na{{background:#999}}
details{{background:#fff;border-radius:8px;margin:12px 0;box-shadow:0 1px 3px rgba(0,0,0,.08)}}
summary{{cursor:pointer;padding:12px 16px;font-weight:600;font-size:15px}}
summary .cnt{{font-weight:400;color:#666;font-size:13px;margin-left:8px}}
.note{{color:#888;font-size:12px}}
</style></head><body>
<h1>Plant BGC prediction evaluation report</h1>
<div class="summary">
<div class="card"><div class="num">{len(results)}</div><div class="lbl">Tested species</div></div>
<div class="card"><div class="num">{tot_bgcs}</div><div class="lbl">Gold-standard BGCs</div></div>
<div class="card"><div class="num">{tot_mapped}</div><div class="lbl">Mapped gold-standard genes</div></div>
<div class="card"><div class="num">{pct(tot_found/tot_mapped if tot_mapped else 0)}</div><div class="lbl">Gene coverage</div></div>
<div class="card"><div class="num">{pct(tot_hit/tot_bgcs if tot_bgcs else 0)}</div><div class="lbl">BGC hit rate (≥1 gene)</div></div>
<div class="card"><div class="num">{pct(tot_recov/tot_bgcs if tot_bgcs else 0)}</div><div class="lbl">Cluster recovery rate (≥50% genes in the same cluster)</div></div>
<div class="card"><div class="num">{pct(tot_pok/tot_pev) if tot_pev else "—"}</div><div class="lbl">Product accuracy ({tot_pok}/{tot_pev})</div></div>
</div>
<p class="note">The gold standard consists of the mapped proteins in species_reference_json (same ID / updated ID / tier A / tier B); unmapped genes of tiers C/D are excluded from the calculation. Missing species: {html.escape(", ".join(missing) or "none")}.</p>
<h2>Per-species summary</h2>
<table><tr><th>Species</th><th>Assembly</th><th>Gold-standard BGCs</th><th>Mapped genes</th><th>Gene coverage</th><th></th><th>BGC hit</th><th></th><th>Cluster recovery</th><th></th><th>Product accuracy</th></tr>"""]

for r in sorted(results, key=lambda x: -x["recov_rate"]):
    pc = "#2e9e5b" if r["recov_rate"] >= 0.7 else ("#e0a51e" if r["recov_rate"] >= 0.3 else "#c94f4f")
    pa = pct(r["prod_acc"]) if r["prod_acc"] is not None else "—"
    parts.append(f'<tr><td>{html.escape(r["species"])}</td><td class="id">{r["asm"]}</td>'
                 f'<td class="num">{r["n_bgcs"]}</td><td class="num">{r["n_mapped"]}</td>'
                 f'<td class="num">{pct(r["gene_recall"])}</td><td>{bar(r["gene_recall"])}</td>'
                 f'<td class="num">{r["n_hit"]}/{r["n_bgcs"]}</td><td>{bar(r["hit_rate"], "#2f6fd6")}</td>'
                 f'<td class="num">{r["n_recov"]}/{r["n_bgcs"]}</td><td>{bar(r["recov_rate"], pc)}</td>'
                 f'<td class="num">{pa}</td></tr>')

parts.append("</table><h2>BGC-level details</h2>")

# Collapse the details by species
by_sp = defaultdict(list)
for d in bgc_details:
    by_sp[d["species"]].append(d)
for sp in sorted(by_sp, key=lambda s: -len(by_sp[s])):
    ds = by_sp[sp]
    nh = sum(1 for d in ds if d["hit"])
    parts.append(f'<details><summary>{html.escape(sp)}<span class="cnt">{len(ds)} BGC · hit {nh}</span></summary>')
    parts.append('<table><tr><th>BGC</th><th>Product</th><th>Class</th><th>Mapped/found genes</th><th>Gene coverage</th><th>Status</th><th>Main predicted cluster</th><th>Product prediction</th><th>Product verdict</th></tr>')
    for d in sorted(ds, key=lambda x: -x["recall"]):
        if d["recov"]:
            st = '<span class="badge ok">Cluster recovered</span>'
        elif d["hit"]:
            st = '<span class="badge part">Partial hit</span>'
        else:
            st = '<span class="badge no">Not detected</span>'
        pj = "—" if d["prod_ok"] is None else ('<span class="badge ok">Correct</span>' if d["prod_ok"] else '<span class="badge no">Wrong</span>')
        parts.append(f'<tr><td class="id">{d["bgc"]}</td><td>{html.escape(d["comp"][:40])}</td><td>{html.escape(d["cls"])}</td>'
                     f'<td class="num">{d["n_found"]}/{d["n_genes"]}</td><td class="num">{pct(d["recall"])}</td>'
                     f'<td>{st}</td><td class="id">{d["cluster"]}</td><td>{html.escape(d["prod_pred"])}</td><td>{pj}</td></tr>')
    parts.append("</table></details>")

parts.append("</body></html>")
with open(OUT_HTML, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts))

print("HTML:", OUT_HTML)
for r in results:
    pa = f'{r["prod_acc"]*100:.0f}%' if r["prod_acc"] is not None else "-"
    print(f'{r["species"]:35s} bgc={r["n_bgcs"]:2d} gene_recall={r["gene_recall"]*100:5.1f}% hit={r["n_hit"]}/{r["n_bgcs"]} recov={r["n_recov"]}/{r["n_bgcs"]} prod={pa}')
print(f'TOTAL bgc={tot_bgcs} gene={pct(tot_found/tot_mapped)} hit={pct(tot_hit/tot_bgcs)} recov={pct(tot_recov/tot_bgcs)} prod={pct(tot_pok/tot_pev) if tot_pev else "-"}')
